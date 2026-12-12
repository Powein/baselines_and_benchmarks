"""Replay the bilateral alignment runs in SI on every common outer endpoint."""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import trimesh
from scipy.spatial import ConvexHull, cKDTree

from sphbench.io import Paths, csv_rows, fingerprint, read_json, save_json, sha256
from sphbench.ir import build, validate
from sphbench.probes import components
from sphbench.trajectory import Trajectory
from summarize_jeske23 import bell_cross_section, connected_sphere_tail, relative, sphere_interior


def write_table(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def median(x):
    return float(np.median(x)) if len(x) else None


def numeric(row, key):
    return float(row[key]) if row.get(key) else None


def sphere_sites():
    i = np.arange(2048)+.5
    y = (1-2*i/len(i))*np.cos(np.deg2rad(15.))
    phi = i*np.pi*(3-np.sqrt(5.))
    r = np.sqrt(1-y*y)
    return np.column_stack((r*np.cos(phi), y, r*np.sin(phi)))


SITES = sphere_sites()


def shell_frame(x, v, dx, case, metric):
    opt = case["probes"]["sphere"]
    rel = x - opt["center_m"]
    radius = opt["radius_m"]
    dist = np.linalg.norm(rel, axis=1)
    skin = (np.abs(dist-radius) <= 2*dx) & (dist > 0)
    speed = np.linalg.norm(v[skin], axis=1)
    polar = np.degrees(np.arccos(np.clip(rel[skin, 1]/dist[skin], -1., 1.)))
    around = (np.abs(rel[:, 1]) <= radius+2*dx)
    lateral = around & (np.hypot(rel[:, 0], rel[:, 2]) > radius+2*dx)
    _, labels = components(x, dx)
    sizes = np.bincount(labels)
    tiny = sizes[labels] <= 8
    shell_labels = np.bincount(labels[skin])
    directions = rel[skin]/dist[skin, None]
    covered = cKDTree(directions).query(SITES)[0]*radius <= 1.1*dx if len(directions) else []
    return dict(shell_n=int(skin.sum()), shell_speed_median=median(speed),
                shell_speed_max=float(speed.max()) if len(speed) else None,
                front_p95_deg=float(np.percentile(polar, 95)) if len(polar) else None,
                eq_sectors=sector_count(rel[skin][(polar >= 75) & (polar < 105)], 16),
                min_band=numeric(metric, "min_shell_azimuth_fraction"),
                tail_bands=numeric(metric, "central_tail_band_fraction"),
                connected_long_tail=int(connected_sphere_tail(rel, dist, labels, radius, dx)),
                covered_surface_fraction=float(np.mean(covered)) if len(covered) else 0.,
                shell_largest_component_fraction=float(shell_labels.max()/skin.sum()) if skin.any() else None,
                side_spray_n=int(lateral.sum()), tiny_within_sphere_height=int((tiny & around).sum()),
                off_main_n=len(x)-int(sizes.max(initial=0)), components_ge9=int((sizes >= 9).sum()))


def sector_count(x, bins):
    phi = (np.arctan2(x[:, 2], x[:, 0])+np.pi) * (bins/(2*np.pi))
    return len(np.unique(np.floor(phi).astype(int) % bins))


def nozzle_meshes(tr, case):
    """Each audited closed tube is an outer convex prism minus its convex bore."""
    meshes = []
    for i, e in enumerate(case["emitters"], 1):
        group = next(g for g in case["groups"] if g["name"] == f"port{i}")
        x = tr.data["x_ref"][group["start"]:group["start"]+group["count"]]
        rel = x-e["origin"]
        axis = np.asarray(e["normal"])
        radius = np.linalg.norm(rel-np.outer(rel @ axis, axis), axis=1)
        rings = np.unique(radius.round(9))
        if len(rings) != 3 or rings[0] != 0:
            raise ValueError("Expected the cap centre, bore and outer wall rings")
        inner = x[np.isclose(radius, rings[1], rtol=0, atol=1e-9)]
        outer_planes, bore_planes = [np.unique(ConvexHull(v).equations.round(13), axis=0) for v in (x, inner)]
        meshes.append((x.min(axis=0), x.max(axis=0), outer_planes, bore_planes))
    return meshes


def nozzle_interiors(x, meshes, threshold):
    hits, deepest = 0, 0.
    for lo, hi, outer, bore in meshes:
        p = x[((x > lo) & (x < hi)).all(axis=1)]
        if len(p):
            outside_bore = np.max(p @ bore[:, :3].T + bore[:, 3], axis=1)
            inside_outer = -np.max(p @ outer[:, :3].T + outer[:, 3], axis=1)
            depth = np.minimum(inside_outer, outside_bore)
            hits += int((depth > threshold).sum())
            deepest = max(deepest, float(depth.max()))
    return hits, deepest


def projected_gap(tree, lo, hi, dx):
    axis = np.arange(-hi, hi+dx/4, dx/2)
    xx, zz = np.meshgrid(axis, axis)
    grid = np.column_stack((xx.ravel(), zz.ravel()))
    radius = np.linalg.norm(grid, axis=1)
    band = grid[(radius >= lo) & (radius < hi)]
    return float((tree.query(band)[0] > 1.1*dx).mean())


def source_pair_heights(x, source, region, dx):
    top, lower = x[region & (source == 0)], x[region & (source == 1)]
    if not len(top) or not len(lower):
        return []
    distance, match = cKDTree(lower).query(top)
    near = distance <= 1.65*dx
    return (top[near, 1]+lower[match[near], 1])/2


def curtain_coverage(curtain, core_y, dx):
    if core_y is None or not len(curtain):
        return None, None
    depth = core_y-float(np.percentile(curtain[:, 1], 5))
    if depth < 6*dx:
        return depth, None
    bands = (curtain[np.abs(curtain[:, 1]-(core_y-depth*f)) <= dx] for f in np.linspace(.25, .75, 5))
    return depth, min(sector_count(band, 48) for band in bands)/48


def bell_frame(x, source, dx, case, metric, *, nozzle_floor_y=None):
    a = case["probes"]["opposed_bell"]["jet_radius_m"]
    r = np.hypot(x[:, 0], x[:, 2])
    jet = r <= .8*a
    interface = source_pair_heights(x, source, jet, dx)
    # After closure, both sources also meet on-axis far below the physical inlets.
    lips = [e["origin"][1] for e in case["emitters"]]
    inlet = jet & (x[:, 1] >= min(lips)-dx) & (x[:, 1] <= max(lips)+dx)
    inlet_pairs = source_pair_heights(x, source, inlet, dx)
    inlet_y = median(inlet_pairs)
    count, label = components(x, dx)
    sizes = np.bincount(label, minlength=count)
    shared = np.intersect1d(label[source == 0], label[source == 1])
    main = label == shared[np.argmax(sizes[shared])] if len(shared) else np.zeros(len(x), bool)
    # A common projected annulus at all resolutions. Count radial paths through
    # all bands within each azimuth sector and measure gaps at finer sample sites.
    edges = np.linspace(1.5*a, 3*a, int(np.ceil(1.5*a/(2*dx)))+1)
    ring = main & (r >= edges[0]) & (r < edges[-1])
    p = x[ring]
    phi = np.arctan2(p[:, 2], p[:, 0])+np.pi
    cells = (np.searchsorted(edges, r[ring], side="right")-1)*24 + (phi*24/(2*np.pi)).astype(int)%24
    counts = np.bincount(cells, minlength=(len(edges)-1)*24).reshape(-1, 24)
    thickness = [np.ptp(np.percentile(p[cells == cell, 1], [10, 90])) + dx
                 for cell in np.flatnonzero(counts.ravel() >= 3)]
    proj = x[main][:, [0, 2]]
    tree = cKDTree(proj)
    inner = x[main & (np.abs(r-1.5*a) <= dx), 1]
    outer = x[main & (np.abs(r-3*a) <= dx), 1]
    free = r >= 1.5*a
    r95 = float(np.percentile(r[free & main], 95)) if (free & main).any() else None
    rim = x[free & main & (r >= .85*r95) & (r <= r95), 1] if r95 else []
    core_y = median(interface)
    depth, flank = curtain_coverage(x[free & main], core_y, dx)
    # Below the solid nozzle back even a fully collapsed sheet is free liquid.
    exposed = free if nozzle_floor_y is None else free | (x[:, 1] < nozzle_floor_y-dx)
    sheet_depth, sheet_flank = curtain_coverage(x[exposed & main], inlet_y, dx)
    box = case["outflows"][0]
    lateral = x[:, [0, 2]]
    lo, hi = np.asarray(box["min"]), np.asarray(box["max"])
    near_side = ((lateral <= lo[[0, 2]]+2*dx) | (lateral >= hi[[0, 2]]-2*dx)).any(axis=1)
    section = bell_cross_section(x, r, main, -.09, dx) if lo[1] < -.09 < hi[1] else {}
    return dict(impact_core_y_m=core_y, core_pairs=len(interface),
                inlet_core_y_m=inlet_y, inlet_core_pairs=len(inlet_pairs),
                mixed_n=int(main.sum()), free_n=int(free.sum()),
                detached_free_n=int((free & ~main).sum()), radial_paths=int((counts > 0).all(axis=0).sum()),
                projected_gap_fraction=projected_gap(tree, 1.5*a, 3*a, dx), cell_thickness_m=median(thickness),
                outer_gap_fraction=projected_gap(tree, 3*a, 4*a, dx), connected_free_r95_m=r95,
                distal_gap_fraction=projected_gap(tree, .7*r95, .9*r95, dx) if r95 else None,
                curtain_depth_p95_m=depth, flank_min_azimuth=flank,
                sheet_depth_p95_m=sheet_depth, sheet_min_azimuth=sheet_flank,
                section90_n=section.get("count"), section90_axis_n=section.get("axis_count_within_dx"),
                section90_radial_p05_m=section.get("radial_p05_m"), section90_radial_median_m=section.get("radial_median_m"),
                outer_minus_inner_y_m=median(outer)-median(inner) if len(outer) and len(inner) else None,
                rim_minus_inner_y_m=median(rim)-median(inner) if len(rim) and len(inner) else None,
                annulus_radius_m=numeric(metric, "annulus_radius_m"),
                lower_ring_radius_m=numeric(metric, "lower_annulus_radius_m"),
                lower_ring_depth_m=numeric(metric, "lower_annulus_depth_m"),
                deepest_main_y_m=float(x[main, 1].min()) if main.any() else None,
                near_side_outflow_n=int(near_side.sum()), near_bottom_outflow_n=int((x[:, 1] <= lo[1]+2*dx).sum()),
                return_fraction=numeric(metric, "annulus_return_fraction"))


def port_total(tag, port, layers):
    deficits = [r for r in layers if r["missing"]]
    empty = [r for r in layers if not r["actual"]]
    return dict(**tag, port=port, due=sum(r["due"] for r in layers), actual=sum(r["actual"] for r in layers),
                short_layers=len(deficits), empty_layers=len(empty),
                first_short_s=deficits[0]["time_s"] if deficits else None,
                first_empty_s=empty[0]["time_s"] if empty else None)


def jeske_port_ledger(run, tag):
    work = run/"native_raw"
    scene, driver = (read_json(work/name) for name in ("scene.json", "driver.json"))
    observed = Counter()
    born = set()
    # The wheel keeps native serials across recycling, including cross-port reuse.
    for outer, frame in enumerate(sorted((work/"frames").glob("frame_*.npz"))):
        with np.load(frame) as f:
            for serial, source in zip(f["serial"].tolist(), f["source"].tolist(), strict=True):
                if serial not in born:
                    born.add(serial)
                    observed[outer, source] += 1
    if len(born) != read_json(work/"native_counts.json")["observed_births"]:
        raise ValueError(f"Missed a native birth in {run}")
    trace = work/"iterations.csv"
    if not trace.exists():  # Historical runs recorded births but no substep clock.
        return [], [dict(**tag, port=i+1, actual=sum(n for (_, p), n in observed.items() if p == i))
                    for i in range(len(scene["Emitters"]))]
    effective = read_json(work/"effective.json")
    real = np.dtype(effective["native_dtype"]).type
    starts = [0.] + [float(r["time_s"]) for r in csv_rows(trace)]
    layers, totals = [], []
    for i, emitter in enumerate(scene["Emitters"]):
        width = emitter["width"]
        axis = np.arange(width)-(width-1)/2
        quota = int((axis[:, None]**2+axis**2 <= (width/2)**2*(1+1e-8)).sum())
        # Emitter.cpp compares the beginning of each step and accumulates in native precision.
        next_due = real(emitter["emitStartTime"])
        period = real(2*effective["particle_radius"])/real(emitter["velocity"])
        port_layers = []
        for step, t in enumerate(starts[:-1]):
            native_t = real(t/driver["time_s"])
            if native_t < next_due or native_t > real(emitter["emitEndTime"]):
                continue
            outer = step//driver["substeps"]+1
            if port_layers and outer == port_layers[-1]["outer_frame"]:
                raise ValueError(f"Multiple external layers between source observations in {run}")
            actual = observed.pop((outer, i), 0)
            if actual > quota:
                raise ValueError(f"Births exceed the external disk capacity in {run}")
            port_layers.append(dict(**tag, port=i+1, layer=len(port_layers)+1, outer_frame=outer, time_s=t,
                                    outer_end_s=outer*driver["outer_dt_s"],
                                    due=quota, actual=actual, missing=quota-actual))
            next_due += period
        layers.extend(port_layers)
        totals.append(port_total(tag, i+1, port_layers))
    if observed:
        raise ValueError(f"Births outside the native emitter clock in {run}")
    return layers, totals


def port_ledger(run, case, tr, solver, tag):
    if solver == "jeske23":
        return jeske_port_ledger(run, tag)
    ledger = list(csv_rows(run/"native_raw/advance/particle_events.csv"))
    births = defaultdict(list)
    for row in ledger:
        if row["event_type"] == "spawn":
            births[int(row["source_id"]), int(row["outer_frame"])].append([float(row[k]) for k in ("x_m", "y_m", "z_m")])
    solids = trimesh.Trimesh(tr.data["x_ref"][tr.nf:], tr.data["tri"]-tr.nf, process=False)
    box = case["outflows"][0]
    layers, totals = [], []
    for port, e in enumerate(case["emitters"]):
        dx, radius = e["spacing"], e["p1"]
        axis = np.arange(-int(radius/dx), int(radius/dx)+1)*dx
        t1 = np.asarray(e["tangent"])
        t2 = np.cross(e["normal"], t1)
        sites = np.array([e["origin"]+i*t1+j*t2 for j in axis for i in axis if np.hypot(i, j) <= radius])
        quota = len(sites)
        wall_gap = solids.nearest.on_surface(sites)[1]
        if wall_gap.min() <= .55*dx:
            raise ValueError("Unexpected solid obstruction in the comparison aperture")
        period = dx/np.dot(e["velocity"], e["normal"])
        n = 0
        port_layers = []
        for frame, t in enumerate(tr.t[tr.outer[:-1]], 1):
            phase = (t-e["t_start"])/period+1e-12
            if t < e["t_start"] or t >= e["t_end"] or phase < n:
                continue
            if phase >= n+1:
                raise ValueError("Multiple layers due at one outer boundary")
            n += 1
            observed = births.pop((port, frame), [])
            actual = len(observed)
            f = tr.frame(tr.outer[frame-1])
            positions = f.x[:tr.nf]
            live = f.active_fluid & ((positions >= box["min"]) & (positions <= box["max"])).all(axis=1)
            owners = tr.data["body_id"][:tr.nf][live]
            free_slots = e["slot_count"]-int((owners == port).sum())
            gap, neighbor = cKDTree(positions[live]).query(sites)
            allowed = gap >= e["clearance"]
            # Both this disk's lattice pitch and the inter-port gap exceed the
            # largest clearance. Other births on this same boundary cannot block a site.
            if (free_slots < quota or actual != allowed.sum() or
                    (actual and cKDTree(observed).query(sites[allowed])[0].max() > 1e-10)):
                raise ValueError(f"Unexplained spawn decision at port {port+1}, frame {frame} in {run}")
            blocked_sources = owners[neighbor[~allowed]]
            port_layers.append(dict(**tag, port=port+1, layer=n, outer_frame=frame, time_s=t,
                                    outer_end_s=tr.t[tr.outer[frame]],
                                    due=quota, actual=actual, missing=quota-actual,
                                    nearest_same_source=int((blocked_sources == port).sum()),
                                    nearest_opposite_source=int((blocked_sources != port).sum()),
                                    frozen_sites_c40=int((gap >= .40*dx).sum()), frozen_sites_c42=int((gap >= .42*dx).sum()),
                                    frozen_sites_c55=int((gap >= .55*dx).sum()),
                                    available_slots=free_slots, min_wall_distance_dx=float(wall_gap.min()/dx)))
        layers.extend(port_layers)
        totals.append(port_total(tag, port+1, port_layers))
    if births or sum(r["actual"] for r in totals) != read_json(run/"audit.json")["spawned_particles"]:
        raise ValueError(f"Unreconciled native birth ledger in {run}")
    return layers, totals


def port_intervals(rows):
    groups = defaultdict(list)
    for r in rows:
        groups[r["run_id"], r["port"]].append(r)
    result = []
    for (_, port), group in groups.items():
        first = group[0]
        tag = {k: first[k] for k in ("case", "arm", "solver", "resolution", "window_ms", "run_id")}
        # Assign the native decision to its observable outer interval. Both clocks
        # use left-closed decision intervals and right-closed output endpoints.
        bounds = np.linspace(0, first["window_ms"]/1000, 6)
        for lower, upper in zip(bounds[:-1], bounds[1:], strict=True):
            selected = [r for r in group if lower+1e-12 < r["outer_end_s"] <= upper+1e-12]
            row = port_total(tag, port, selected)
            row.update(start_s=lower, end_s=upper, fulfillment=row["actual"]/row["due"] if row["due"] else None)
            result.append(row)
        if any(sum(r[k] for r in result[-5:]) != sum(r[k] for r in group) for k in ("actual", "due")):
            raise ValueError("Port decision outside the reporting clock")
    return result


def diagnostics(run, case, meta, summary):
    work = run/"native_raw"
    if meta["solver"] == "jeske23":
        effective = read_json(work/"effective.json")
        scene = read_json(work/"scene.json")
        driver = read_json(work/"driver.json")
        trace = work/"iterations.csv"
        fields = ("iterations", "iterationsV", "surfaceTensionIterations")
        diag = dict(material=effective["material"], pressure_settings=effective["pressure"],
                    viscosity_method=scene["Materials"][0]["viscosityMethod"],
                    nozzle_speeds_m_s=[e["velocity"]*driver["length_m"]/driver["time_s"] for e in scene["Emitters"]],
                    kernel=effective["simulation"]["kernel"], grad_kernel=effective["simulation"]["gradKernel"],
                    rest_mass_kg=effective["particle_mass_kg"], native_counts=read_json(work/"native_counts.json"))
        if trace.exists():
            rows = list(csv_rows(trace))
            limits = [effective["pressure"]["maxIterations"], effective["pressure"]["maxIterationsV"],
                      effective["material"]["surfaceTensionMaxIter"]]
            diag["iterations"] = {}
            for k, limit in zip(fields, limits, strict=True):
                v = [int(r[k]) for r in rows]
                diag["iterations"][k] = dict(mean=float(np.mean(v)), max=max(v), at_limit=v.count(limit))
        files = ["effective.json", "scene.json", "driver.json", "stdout.log", "stderr.log", "native_counts.json"]
        logs = list((work/"output").rglob("SPH_log.txt"))
        diag["logger_warnings_errors"] = [line for path in logs for line in path.read_text().splitlines()
                                         if any(level in line.lower() for level in ("] warn:", "] warning:", "] error:", "] fatal:"))]
        diag["stderr_bytes"] = (work/"stderr.log").stat().st_size
        files += ["iterations.csv"] if trace.exists() else []
    else:
        work = work/"advance"
        stage = read_json(run/"audit.json")["stages"][0]
        rows = list(csv_rows(work/"steps.csv"))
        accepted = [int(r["newton_count"]) for r in rows if r["accepted"] == "1"]
        rejected = list(csv_rows(work/"rejections.csv"))
        linear_ids = {r["solve_id"] for r in csv_rows(work/"linear_solves.csv") if r["stage"] == "joint"}
        if len(accepted) != stage["accepted_segments"] or len(rejected) != summary["bisection_rejections"]:
            raise ValueError(f"Native iteration/segment ledgers disagree in {run}")
        ini = dict(line.split("=", 1) for line in (work/"physics.ini").read_text().splitlines() if "=" in line)
        diag = dict(physics_ini=ini, audit=stage, accepted_newton_total=sum(accepted),
                    accepted_newton_median=median(accepted), accepted_newton_max=max(accepted),
                    joint_linearizations_all_attempts=len(linear_ids),
                    rejections=len(rejected), max_true_linear_residual=summary["max_true_linear_residual"])
        files = ["physics.ini", "emitters.txt", "particle_events.csv", "steps.csv", "rejections.csv",
                 "segments.csv", "linear_solves.csv"]
    diag["native_files_sha256"] = {name: sha256(work/name) for name in files}
    return diag


def measure(run, out):
    meta, s = (read_json(run/name) for name in ("run_meta.json", "summary.json"))
    case = validate(run/"case_bundle")
    if meta["status"] != "completed" or s["status"] != "completed":
        raise ValueError(f"Expected completed run {run}")
    with TemporaryDirectory() as temp:
        rebuilt = build(Paths(), s["case"], s["arm"], s["resolution"], Path(temp)/"case",
                        case.get("validation_window_s"))
        if fingerprint(case) != meta["case_sha256"] or fingerprint(validate(rebuilt)) != meta["case_sha256"]:
            raise ValueError(f"Archived inputs differ from the registered arm in {run}")
    tr = Trajectory(run/"standard_trajectory")
    metrics = [r for r in csv_rows(run/"metrics.csv") if r["outer"] == "1"]
    tag = dict(case=s["case"], arm=s["arm"], solver=s["solver"], resolution=s["resolution"],
               window_ms=round(1000*tr.t[-1]), run_id=run.name)
    sphere = "sphere" in case["probes"]
    frames = []
    tubes = nozzle_meshes(tr, case)
    nozzle_floor_y = min(tube[0][1] for tube in tubes)
    for index, m in zip(tr.outer, metrics, strict=True):
        f = tr.frame(index)
        if abs(f.t_s-float(m["t_s"])) > 1e-12:
            raise ValueError("Mismatched outer clocks")
        x = f.x[:tr.nf][f.active_fluid]
        v = f.v[:tr.nf][f.active_fluid]
        if sphere:
            values = shell_frame(x, v, tr.info["dx_m"], case, m)
        else:
            source = tr.data["body_id"][:tr.nf][f.active_fluid]
            values = bell_frame(x, source, tr.info["dx_m"], case, m, nozzle_floor_y=nozzle_floor_y)
        density = f.rho[f.active_fluid]
        density = density[np.isfinite(density)]/case["physics"]["rho0"]
        tube_hits, tube_depth = nozzle_interiors(x, tubes, 1e-6*tr.info["dx_m"])
        frames.append(dict(**tag, t_s=f.t_s, active=len(x), vmax_m_s=numeric(m, "max_speed_m_s"),
                           nozzle_interior_n=tube_hits, nozzle_interior_depth_m=tube_depth,
                           density_ratio_p99=float(np.percentile(density, 99)) if len(density) else None, **values))
    info = dict(**tag, run=relative(run, out), case_sha256=meta["case_sha256"],
                rebuilt_case_matched=True,
                solids_sha256=case["hashes"]["solids_sha256"], metrics_sha256=sha256(run/"metrics.csv"),
                benchmark_version=meta["benchmark_version"], solver_version=meta["solver_version"],
                wall_s=s["wall_time_s"], outer_endpoints=len(frames),
                nozzle_interior_particle_frames=sum(r["nozzle_interior_n"] for r in frames),
                deepest_nozzle_interior_m=max(r["nozzle_interior_depth_m"] for r in frames),
                params=diagnostics(run, case, meta, s), emitters=case["emitters"])
    if sphere:
        info.update(sphere_interior(run, case))
    layers, totals = ([], []) if sphere else port_ledger(run, case, tr, s["solver"], tag)
    return info, frames, layers, totals


def window(info, frames):
    sphere = "sphere" in info["case"]
    end = frames[-1]["t_s"]
    # Preserve the published 72–120 ms window; long runs use their final fifth.
    start = .072 if not sphere and abs(end-.12) < 1e-12 else .8*end
    tail = [r for r in frames if r["t_s"] >= start-1e-12]
    result = {k: info[k] for k in ("case", "arm", "solver", "resolution", "window_ms", "run_id", "wall_s")}
    result.update(tail_start_s=start, tail_frames=len(tail),
                  active_max=max(r["active"] for r in frames), active_final=frames[-1]["active"],
                  vmax_full_m_s=max(r["vmax_m_s"] for r in frames if r["vmax_m_s"] is not None))
    if sphere:
        if sum(r["connected_long_tail"] for r in tail) != info["connected_tail_endpoints"]:
            raise ValueError("Sphere tail counts disagree between the two endpoint traversals")
        fields = ("active", "min_band", "eq_sectors", "covered_surface_fraction", "shell_n", "shell_speed_median",
                  "shell_speed_max", "side_spray_n", "tiny_within_sphere_height", "components_ge9",
                  "shell_largest_component_fraction")
        result.update(complete_five_bands=sum(r["min_band"] == 1 for r in tail),
                      full_tail_bands=sum(r["tail_bands"] == 1 for r in tail),
                      connected_long_tail=info["connected_tail_endpoints"], final_front_p95_deg=frames[-1]["front_p95_deg"],
                      shell_vmax_full_m_s=max(r["shell_speed_max"] for r in frames if r["shell_speed_max"] is not None),
                      sphere_interior_particle_frames=info["sphere_interior_particle_frames"],
                      deepest_sphere_interior_m=info["deepest_sphere_interior_m"])
    else:
        fields = ("impact_core_y_m", "radial_paths", "projected_gap_fraction", "outer_gap_fraction", "distal_gap_fraction",
                  "cell_thickness_m", "outer_minus_inner_y_m", "rim_minus_inner_y_m", "connected_free_r95_m",
                  "curtain_depth_p95_m", "flank_min_azimuth",
                  "inlet_core_y_m", "sheet_depth_p95_m", "sheet_min_azimuth",
                  "annulus_radius_m", "return_fraction", "detached_free_n", "deepest_main_y_m",
                  "lower_ring_radius_m", "lower_ring_depth_m", "near_side_outflow_n", "near_bottom_outflow_n")
        result.update(first_mixed_s=next((r["t_s"] for r in frames if r["mixed_n"]), None),
                      first_core_contact_s=next((r["t_s"] for r in frames if r["core_pairs"]), None),
                      first_near_side_s=next((r["t_s"] for r in frames if r["near_side_outflow_n"]), None),
                      first_near_bottom_s=next((r["t_s"] for r in frames if r["near_bottom_outflow_n"]), None),
                      all_radial_paths=sum(r["radial_paths"] == 24 for r in tail),
                      zero_detached_frames=sum(r["detached_free_n"] == 0 for r in tail),
                      detached_fraction_med=median([r["detached_free_n"]/r["free_n"] for r in tail if r["free_n"]]),
                      flank_samples=sum(r["flank_min_azimuth"] is not None for r in tail),
                      flank_complete=sum(r["flank_min_azimuth"] == 1 for r in tail),
                      sheet_samples=sum(r["sheet_min_azimuth"] is not None for r in tail),
                      sheet_complete=sum(r["sheet_min_azimuth"] == 1 for r in tail),
                      first_axis_at_90mm_s=next((r["t_s"] for r in frames if r["section90_axis_n"]), None),
                      return_samples=sum(r["return_fraction"] is not None for r in tail),
                      return_10pct_frames=sum((r["return_fraction"] or 0) >= .10 for r in tail))
    for key in fields + ("density_ratio_p99",):
        result[key+"_med"] = median([r[key] for r in tail if r[key] is not None])
    return result


def solver_cost(info):
    row = {k: info[k] for k in ("case", "arm", "solver", "resolution", "window_ms", "run_id", "wall_s")}
    p = info["params"]
    if "audit" in p:
        row.update({k: p[k] for k in ("accepted_newton_total", "accepted_newton_median", "accepted_newton_max",
                                       "joint_linearizations_all_attempts", "rejections", "max_true_linear_residual")})
        row.update({k: p["audit"][k] for k in ("accepted_segments", "fluid_solid_hits", "solid_solid_hits",
                    "tet_segment_failures", "spawn_clearance_failures", "spawned_particles",
                    "despawned_particles", "mass_balance_error_kg")})
    else:
        row.update(native_steps=p["native_counts"]["native_steps"], observed_births=p["native_counts"]["observed_births"],
                   warnings_errors=len(p["logger_warnings_errors"]), stderr_bytes=p["stderr_bytes"])
        for name, stats in p.get("iterations", {}).items():
            row.update({name+"_"+k: v for k, v in stats.items()})
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--runs", type=Path, nargs="+")
    src.add_argument("--from-index", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    runs = args.runs or [args.from_index.parent/r["run"] for r in read_json(args.from_index)]
    index, spheres, bells, layers, ports = [], [], [], [], []
    sphere_windows, bell_windows = [], []
    for run in runs:
        info, frames, per_layer, per_port = measure(run.resolve(), out)
        index.append(info)
        (spheres if "sphere" in info["case"] else bells).extend(frames)
        (sphere_windows if "sphere" in info["case"] else bell_windows).append(window(info, frames))
        layers.extend(per_layer)
        ports.extend(per_port)
    for name, rows in (("sphere_endpoints", spheres), ("bell_endpoints", bells),
                       ("sphere_windows", sphere_windows), ("bell_windows", bell_windows),
                       ("cuda_port_layers", [r for r in layers if r["solver"] == "sphipc_cuda"]),
                       ("jeske_port_layers", [r for r in layers if r["solver"] == "jeske23"]),
                       ("port_totals", ports), ("port_intervals", port_intervals(layers)),
                       ("solver_costs", [solver_cost(info) for info in index])):
        if rows:
            write_table(out/f"{name}.csv", rows)
    save_json(out/"run_index.json", index)


if __name__ == "__main__":
    main()
