"""Collect stage endpoints and a shared droplet frame from the accepted sponge trajectories."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree

from sphbench.io import read_json, save_json, sha256
from sphbench.ir import verify_controls
from sphbench.trajectory import Trajectory


def read_run(run):
    case = read_json(run/"case_bundle/case.json")
    summary = read_json(run/"summary.json")
    audit = read_json(run/"audit.json")
    if summary["status"] != "completed" or not (audit["passed"] and audit["mass_budget_passed"]):
        raise ValueError(f"Expected a completed, audited trajectory in {run}")
    trajectory = Trajectory(run/"standard_trajectory")
    metrics = np.genfromtxt(run/"metrics.csv", names=True, delimiter=",", encoding="utf-8")
    if not np.array_equal(metrics["t_s"], trajectory.t):
        raise ValueError(f"Metric timestamps differ from the accepted clock in {run}")
    return case, metrics, trajectory


def trial_times(case, metrics):
    """Use the primary arm's outer clock so the comparison can reopen the exact same frame."""
    times = [("initial", 0.)]
    end = 0.
    for stage in case["stages"]:
        end += stage["duration_s"]
        times.append((stage["name"], end))
    outer = metrics[metrics["outer"] == 1]
    remaining = outer["detached_fall_water_kg"]-outer["largest_detached_fall_kg"]
    if remaining.max() > 0:
        times.append(("peak_mass_outside_largest_detached_drop", outer["t_s"][np.argmax(remaining)]))
    return times


def bracketed_water(triangles, points, mass, dx):
    """Count water with actual P1 surface intersections on both sides along a world axis."""
    bounds = triangles.reshape(-1, 3)
    inside = ((points > bounds.min(axis=0)) & (points < bounds.max(axis=0))).all(axis=1)
    points, mass = points[inside], mass[inside]
    bracket = np.zeros((len(points), 3), bool)
    for axis, plane in enumerate(((1, 2), (0, 2), (0, 1))):
        uv = triangles[:, :, plane]
        a, b = uv[:, 1]-uv[:, 0], uv[:, 2]-uv[:, 0]
        det = a[:, 0]*b[:, 1]-a[:, 1]*b[:, 0]
        usable = np.abs(det) > 1e-13*np.linalg.norm(a, axis=1)*np.linalg.norm(b, axis=1)
        if not usable.any():
            continue
        uv, a, b, det = uv[usable], a[usable], b[usable], det[usable]
        heights = triangles[usable, :, axis]
        centers = uv.mean(axis=1)
        tree = cKDTree(centers)
        radius = np.linalg.norm(uv-centers[:, None], axis=2).max()*(1.+1e-12)
        for start in range(0, len(points), 256):
            q = points[start:start+256]
            neighbors = tree.query_ball_point(q[:, plane], radius)
            sizes = np.fromiter(map(len, neighbors), int, len(q))
            if not sizes.any():
                continue
            i = np.repeat(np.arange(len(q)), sizes)
            j = np.concatenate([group for group in neighbors if group]).astype(int)
            d = q[i][:, plane]-uv[j, 0]
            s = (d[:, 0]*b[j, 1]-d[:, 1]*b[j, 0])/det[j]
            t = (a[j, 0]*d[:, 1]-a[j, 1]*d[:, 0])/det[j]
            hit = (s >= -1e-10) & (t >= -1e-10) & (s+t <= 1.+1e-10)
            delta = heights[j, 0]+s*(heights[j, 1]-heights[j, 0])+t*(heights[j, 2]-heights[j, 0])-q[i, axis]
            lower, upper = np.zeros(len(q), bool), np.zeros(len(q), bool)
            lower[i[hit & (delta < -.5*dx)]] = True
            upper[i[hit & (delta > .5*dx)]] = True
            bracket[start:start+len(q), axis] = lower & upper
    return mass[bracket[:, 0] & bracket[:, 2]].sum(), mass[bracket.all(axis=1)].sum()


def geometry_readings(case, trajectory, frame_id):
    basin = case["probes"]["sponge_squeeze"]
    radius, lip = basin["well_radius_m"], basin["well_lip_y_m"]
    dx = case["physics"]["diameter"]
    frame = trajectory.frame(frame_id)
    x = frame.x[:trajectory.nf][frame.active_fluid]
    mass = trajectory.data["mass"][:trajectory.nf][frame.active_fluid]
    xz = x[:, (0, 2)]
    inside = np.linalg.norm(xz, axis=1) <= radius
    wet = inside & (x[:, 1] >= 0.) & (x[:, 1] <= lip)
    apron = (~inside & (np.abs(xz) <= basin["chamber_half_width_m"]).all(axis=1)
             & (x[:, 1] >= lip) & (x[:, 1] <= lip+1.25*dx))
    coverage = 0.
    if wet.any():
        axis = np.arange(-radius+.25*dx, radius, .5*dx)
        sites = np.stack(np.meshgrid(axis, axis), axis=-1).reshape(-1, 2)
        sites = sites[np.linalg.norm(sites, axis=1) <= radius]
        distance, _ = cKDTree(xz[wet]).query(sites, distance_upper_bound=dx)
        coverage = np.isfinite(distance).mean()
    foam = next(g for g in case["groups"] if g["name"] == basin["sponge"])
    faces = trajectory.data["tri"]
    foam_surface = faces[trajectory.data["body_id"][faces[:, 0]] == foam["id"]]
    horizontal, all_axes = bracketed_water(frame.x[foam_surface], x, mass, dx)
    return mass[apron].sum(), coverage, horizontal, all_axes


def screen_discharge(case, trajectory, events):
    """Bin each particle's first downward crossing of a plane just below the welded screen."""
    opt = case["probes"]["screen_drainage"]
    group = next(g for g in case["groups"] if g["name"] == opt["screen"])
    data = trajectory.data
    faces = data["tri"][data["body_id"][data["tri"][:, 0]] == group["id"]]
    nodes = np.unique(faces)
    # For this closed, welded surface, E=3F/2 and its genus is the number of apertures.
    apertures = 1-(len(nodes)-len(faces)//2)//2
    side = int(np.sqrt(apertures))
    if side*side != apertures or case["emitters"] or case["outflows"]:
        raise ValueError("Discharge bins require a square screen and fixed particle inventory")
    wire = data["x_ref"][nodes]
    edges = [np.linspace(wire[:, a].min(), wire[:, a].max(), side+1) for a in (0, 2)]
    plane = opt["rack_bottom_y_m"]-1.5*case["physics"]["diameter"]
    mass = data["mass"][:trajectory.nf]
    counts = np.zeros((side, side), int)
    water = np.zeros_like(counts, float)
    passed = np.zeros(len(mass), bool)
    by_frame = {}
    for name, t in events:
        i = int(np.abs(trajectory.t-t).argmin())
        if abs(trajectory.t[i]-t) > 1e-12:
            raise ValueError(f"Discharge event has no accepted frame at {t}")
        by_frame.setdefault(i, []).append(name)
    snapshots = {}
    previous = data["x"][0, :len(mass)]
    for i in range(max(by_frame)+1):
        x = data["x"][i, :len(mass)]
        first = ~passed & (previous[:, 1] >= plane) & (x[:, 1] < plane)
        if first.any():
            start, delta = previous[first], x[first]-previous[first]
            xyz = start+delta*((plane-start[:, 1])/delta[:, 1])[:, None]
            counts += np.histogram2d(xyz[:, 0], xyz[:, 2], bins=edges)[0].astype(int)
            water += np.histogram2d(xyz[:, 0], xyz[:, 2], bins=edges, weights=mass[first])[0]
            passed[first] = True
        previous = x
        if i in by_frame:
            total = float(water.sum())
            record = dict(time_s=float(trajectory.t[i]), inside_grid_kg=total, particles=int(counts.sum()),
                          outside_grid_particles=int(passed.sum()-counts.sum()),
                          outside_grid_kg=float(mass[passed].sum()-total) if passed.sum() != counts.sum() else 0.,
                          cells_with_six_or_more_particles=int((counts >= 6).sum()),
                          largest_cell_fraction=float(water.max()/total) if total else None,
                          mass_kg_by_x_z=water.tolist(), particle_count_by_x_z=counts.tolist())
            snapshots.update({name: record for name in by_frame[i]})
    return dict(plane_y_m=plane, x_edges_m=edges[0].tolist(), z_edges_m=edges[1].tolist(), events=snapshots)


def write_readings(runs, output):
    data = [read_run(run) for run in runs]
    if len(data) == 2:
        verify_controls([run/"case_bundle" for run in runs], "with_surface_tension", ["physics.surface_tension"],
                        ["solids_sha256", "initial_liquid_sha256"])
        if [case["arm_id"] for case, _, _ in data] != ["with_surface_tension", "no_surface_tension"]:
            raise ValueError("Supply the surface-tension arm first and its matched control second")
    output.mkdir(parents=True, exist_ok=True)
    times = trial_times(*data[0][:2])
    discharge = output/"screen_discharge.json"
    save_json(discharge, {case["arm_id"]: screen_discharge(case, trajectory, times) for case, _, trajectory in data})
    stage_file = output/"stage_readings.csv"
    with stage_file.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["arm", "event", *data[0][1].dtype.names, "apron_near_water_kg", "well_projected_water_fraction",
                         "sponge_bracketed_xz_water_kg", "sponge_bracketed_xyz_water_kg"])
        for case, metrics, trajectory in data:
            measured = {}
            for name, t in times:
                i = int(np.abs(metrics["t_s"]-t).argmin())
                if not metrics["outer"][i] or abs(metrics["t_s"][i]-t) > 1e-12:
                    raise ValueError(f"Missing shared outer frame at {t} s for {case['arm_id']}")
                values = [x if np.isfinite(x) else "" for x in metrics[i]]
                if i not in measured:
                    measured[i] = geometry_readings(case, trajectory, i)
                writer.writerow([case["arm_id"], name, *values, *measured[i]])

    figure, axes = plt.subplots(2, 3, figsize=(11.6, 5.9), layout="constrained", sharex=True)
    panels = [("pore_water_kg", 1000., "Water in sponge pores (g)"),
              ("well_water_kg", 1000., "Water in round well (g)"),
              ("sponge_core_compression", 100., "Core compression (%)"),
              ("screen_underside_resident_kg", 1000., "Water on screen ≥4 ms (g)"),
              ("duck_large_resident_above_lip_kg", 1e6, "Water on large duck ≥4 ms (mg)"),
              ("duck_small_resident_above_lip_kg", 1e6, "Water on small duck ≥4 ms (mg)")]
    for ax, (field, scale, title) in zip(axes.flat, panels):
        for case, metrics, _ in data:
            on = case["physics"]["surface_tension"] > 0.
            ax.plot(metrics["t_s"]*1000., metrics[field]*scale, color="#146f88" if on else "#ab5528",
                    linestyle="-" if on else "--", lw=1.6, label=f"{case['physics']['surface_tension']:g} N/m")
        ax.set_title(title, fontsize=10)
        ax.grid(axis="y", alpha=.2)
        ax.margins(x=0.)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0, 0].legend(frameon=False, fontsize=9)
    for ax in axes[1]:
        ax.set_xlabel("Time (ms)")
    image = output/"physical_curves.png"
    figure.savefig(image, dpi=160)
    plt.close(figure)
    save_json(output/"readings_sources.json", dict(
        events_s=dict(times), stage_readings_sha256=sha256(stage_file), figure_sha256=sha256(image),
        screen_discharge_sha256=sha256(discharge),
        floor_sampling=dict(apron_height_above_lip_dx=1.25, well_footprint_pitch_dx=.5,
                            well_footprint_particle_radius_dx=1., well_water_at_or_below_lip=True),
        pore_crosscheck=dict(surface="actual deformed sponge triangles", minimum_hit_distance_dx=.5,
                             required_intersections="one in each signed direction for every indicated world axis"),
        sources=[dict(arm=case["arm_id"], run=str(run), metrics_sha256=sha256(run/"metrics.csv"),
                      audit_sha256=sha256(run/"audit.json")) for run, (case, _, _) in zip(runs, data)]))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("primary", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--control", type=Path)
    args = cli.parse_args()
    write_readings([run.resolve() for run in (args.primary, args.control) if run], args.out)
