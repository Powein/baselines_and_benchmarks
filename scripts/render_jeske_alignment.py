"""Publish fixed-clock views of a viscosity scan or a cross-material comparison."""
import argparse
from collections import defaultdict
from functools import partial
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np

from sphbench.io import csv_rows, fingerprint, read_json, save_json, sha256
from sphbench.ir import validate, verify_controls
from sphbench.trajectory import Trajectory
from sphbench.visuals import Panels, curves, render
from summarize_jeske23 import relative, verify_movie


def check_inputs(runs, *, shared_inlets=False):
    common, clock, binaries = None, None, {}
    records = []
    for run in runs:
        case = validate(run/"case_bundle")
        meta = read_json(run/"run_meta.json")
        summary = read_json(run/"summary.json")
        tr = Trajectory(run/"standard_trajectory")
        end = sum(s["duration_s"] for s in case["stages"])
        if (meta["status"] != "completed" or summary["status"] != "completed"
                or meta["case_sha256"] != fingerprint(case) or abs(tr.t[-1]-end) > 1e-12):
            raise ValueError(f"Incomplete clock or input fingerprint mismatch in {run}")
        geom = [{k: e[k] for k in ("shape", "p1", "p2", "origin", "normal", "tangent", "spacing", "t_start", "t_end")}
                for e in case["emitters"]]
        controls = [case["case_id"], case["resolution"], case["hashes"]["solids_sha256"],
                    case["physics"]["diameter"], case["counts"]["initial_active_liquid"],
                    case["outflows"], case["visualization"]["bounds_m"], geom]
        if shared_inlets:
            controls += [case["emitters"], case["hashes"]["initial_liquid_sha256"], case["stages"], case["visualization"]]
        times = tr.t[tr.outer]
        if common is None:
            common, clock = controls, times.copy()
        elif common != controls or times.shape != clock.shape or not np.allclose(times, clock, rtol=0, atol=1e-12):
            raise ValueError("The physical geometry, camera or outer clock differs")
        solver = meta["solver"]
        binary = meta["solver_version"]["executable_sha256"]
        if binaries.setdefault(solver, binary) != binary:
            raise ValueError(f"Different {solver} binaries")
        records.append(dict(arm=case["arm_id"], solver=solver, case_sha256=meta["case_sha256"]))
    return records, binaries


def phase_plates(runs, out):
    panels = {read_json(run/"summary.json")["arm"]: Panels(run, 1.) for run in runs}
    for time in (.22, .6):
        fig, axes = plt.subplots(4, 5, figsize=(12, 11), layout="constrained")
        for group, adhesion in enumerate((1500, 750)):
            for col, visc in enumerate((.20, .05, .01, .001, 0.)):
                panel = panels[f"b{adhesion}_v{round(visc*1000):03d}"]
                for row, view in enumerate(("slice_xy", "iso")):
                    ax = axes[2*group+row, col]
                    panel.draw(ax, panel.tr.at_time(time), view, panel.vis["bounds_m"], label=False)
                    if row == 0:
                        ax.set_title(f"Viscosity {visc:g}", fontsize=10)
                    if col == 0:
                        ax.set_ylabel(f"Boundary {adhesion}\n{view} (mm)", fontsize=9)
        fig.suptitle(f"Jeske covered sphere at {time*1000:.0f} ms", fontsize=15)
        fig.savefig(out/f"sphere_scan_{round(time*1000)}ms.png", dpi=140)
        plt.close(fig)


def endpoint_views(runs, out, filename="endpoint_views.png", *, show_wall=False):
    vmax = max(read_json(run/"summary.json")["max_speed_m_s"] for run in runs)
    panels = [Panels(run, vmax) for run in runs]
    rows = 3 if show_wall else 2
    fig, axes = plt.subplots(rows, len(runs), figsize=(3*len(runs), 3.1*rows), squeeze=False, layout="constrained")
    wall_counts = []
    for col, panel in enumerate(panels):
        f = panel.tr.frame(-1)
        for row, view in enumerate(("slice_xy", "iso")):
            ax = axes[row, col]
            panel.draw(ax, f, view, panel.vis["bounds_m"], label=False)
            if col == 0:
                ax.set_ylabel(f"{view} (mm)")
        axes[0, col].set_title(panel.label, fontsize=9)
        if show_wall:
            scene = read_json(runs[col]/"native_raw/scene.json")
            tension = read_json(runs[col]/"native_raw/effective.json")["material"]["surfaceTension"]
            upper, lower = (e["velocity"] for e in scene["Emitters"])
            inlet = "equal speeds" if upper == lower else "balanced"
            axes[0, col].set_title(f"Jeske23 {tension:.0f} · {inlet}", fontsize=9)
            x = f.x[:panel.tr.nf][f.active_fluid]
            azimuth = np.degrees(np.arctan2(x[:, 2], x[:, 0]))
            # Occupancy of the whole circumference below the nozzle, independent of camera occlusion.
            dy_mm = 2e3*panel.tr.info["dx_m"]
            heights = np.arange(-120., -20.+dy_mm/2, dy_mm)
            counts, angles, _ = np.histogram2d(azimuth, x[:, 1]*1000,
                                                bins=(np.linspace(-180., 180., 49), heights))
            wall_counts.append(dict(empty_cells=int(np.count_nonzero(counts == 0)), total_cells=counts.size))
            ax = axes[2, col]
            ax.pcolormesh(angles, heights, counts.T > 0, cmap=ListedColormap(["white", "#236685"]), vmin=0, vmax=1)
            ax.set(xlabel="Azimuth (deg)", xticks=[-180, -90, 0, 90, 180], ylim=(heights[0], heights[-1]))
            if col == 0:
                ax.set_ylabel("Wall occupancy · Y (mm)")
    fig.suptitle(f"{panels[0].case} at {panels[0].tr.t[-1]*1000:.0f} ms")
    fig.savefig(out/filename, dpi=150)
    plt.close(fig)
    return wall_counts


def curve_values(samples, key, scale):
    if key == "detached":
        values = [int(r["detached_free_n"])/int(r["free_n"]) if int(r["free_n"]) else np.nan for r in samples]
    else:
        values = [float(r[key]) if r[key] else np.nan for r in samples]
    return np.asarray(values)*scale


def material_pairs(settings):
    matrix = settings.get("matrix")
    return [tuple((matrix[level][solver] if matrix is not None else f"long_{level}", solver)
                  for solver in ("sphipc_cuda", "jeske23")) for level in ("high", "low")]


def study_controls(data):
    path = data/"controls.json"
    return read_json(path) if path.is_file() else {}


def measured_curves(runs, path, data, *, long_window=False):
    first = read_json(runs[0]/"summary.json")
    sphere = "sphere" in first["case"]
    table = "sphere_endpoints.csv" if sphere else "bell_endpoints.csv"
    rows = list(csv_rows(data/table))
    fields = ([("min_band", 100, "Least-covered band (%)"), ("covered_surface_fraction", 100, "Projected sphere area (%)"),
               ("shell_n", 1, "Particles within 2 Δx"), ("shell_speed_median", 1, "Median shell speed (m/s)")] if sphere else
              [("impact_core_y_m", 1000, "Jet core interface y (mm)"), ("annulus_radius_m", 1000, "Annulus radius (mm)"),
               ("outer_gap_fraction", 100, "Uncovered outer annulus (%)"), ("detached", 100, "Detached outer particles (%)")])
    if long_window and sphere:
        fields += [("side_spray_n", 1, "Particles lateral to sphere"), ("connected_long_tail", 1, "Connected long tail (0 or 1)")]
    elif long_window:
        fields[0] = ("inlet_core_y_m", 1000, "Jet interface between inlets (mm)")
        fields[2] = ("distal_gap_fraction", 100, "Uncovered distal annulus (%)")
        fields += [("lower_ring_depth_m", 1000, "Depth of downstream ring (mm)"),
                   ("return_fraction", 100, "Downstream contraction (%)"),
                   ("sheet_depth_p95_m", 1000, "Core to 5th percentile sheet Y (mm)"),
                   ("sheet_min_azimuth", 100, "Least-covered flank band (%)")]
    nrows = len(fields)//2
    fig, axes = plt.subplots(nrows, 2, figsize=(9.3, 2.65*nrows+.7), layout="constrained")
    for run in runs:
        s = read_json(run/"summary.json")
        selected = [r for r in rows if r["run_id"] == run.name]
        if not selected:
            raise ValueError(f"Missing endpoint measurements for {run}")
        for ax, (key, scale, ylabel) in zip(axes.flat, fields, strict=True):
            ax.plot([1000*float(r["t_s"]) for r in selected], curve_values(selected, key, scale), linewidth=1.45,
                    label=f"{s['solver'].replace('sphipc_cuda','CUDA')}  {s['arm']}")
            ax.set(xlabel="Physical time (ms)", ylabel=ylabel)
            ax.grid(alpha=.2)
    if long_window:
        # Each of the four pairings uses the same physical axes for this scene.
        window_ms = round(1000*first["final_time_s"])
        high, low = material_pairs(study_controls(data).get(first["case"], {}))
        reference = [r for r in rows if (r["arm"], r["solver"]) in high+low and
                     (r["case"], r["resolution"], int(r["window_ms"])) ==
                     (first["case"], first["resolution"], window_ms)]
        for ax, (key, scale, _) in zip(axes.flat, fields, strict=True):
            vals = curve_values(reference, key, scale)
            finite = vals[np.isfinite(vals)]
            if len(finite):
                low, high = finite.min(), finite.max()
                pad = .04*((high-low) or max(abs(high), 1.))
                ax.set_ylim(low-pad, high+pad)
            ax.set_xlim(0, window_ms)
    axes[0, 0].legend(fontsize=7)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def publish_comparison(runs, out, data=None, inlet_runs=()):
    records, binaries = check_inputs(runs, shared_inlets=data is not None)
    out.mkdir(parents=True, exist_ok=True)
    endpoint_views(runs, out)
    writer = partial(measured_curves, data=data, long_window=True) if data is not None else curves
    render(runs, out, comparison=True, dual_view_keyframes=data is not None, curve_writer=writer)
    for record, run in zip(records, runs, strict=True):
        record["path"] = relative(run, out)
    manifest = dict(runs=records, solver_sha256=binaries, video="comparison_side_by_side.mp4")
    plates = ["endpoint_views.png", "comparison_keyframes.png", "comparison_curves.png"]
    if inlet_runs:
        inlet_records, _ = check_inputs(inlet_runs)
        filename = "inlet_controls.png"
        wall_counts = endpoint_views(inlet_runs, out, filename, show_wall=True)
        plates.append(filename)
        manifest["inlet_controls"] = [dict(**record, path=relative(run, out), wall_occupancy=cells)
                                      for record, run, cells in zip(inlet_records, inlet_runs, wall_counts, strict=True)]
    manifest["image_sha256"] = {name: sha256(out/name) for name in plates}
    manifest["playback_json_fingerprint"] = fingerprint(read_json(out/"playback.json"))
    save_json(out/"comparison_manifest.json", manifest)
    save_json(out/"video_check.json", dict(**verify_movie(out, out), manifest_json_fingerprint=fingerprint(manifest)))


def material_matrix(runs, out, data):
    cases = defaultdict(dict)
    controls = study_controls(data)
    for run in runs:
        summary = read_json(run/"summary.json")
        if not summary["arm"].startswith("long_"):
            continue
        key = (summary["arm"], summary["solver"])
        case = cases[summary["case"]]
        if key in case:
            raise ValueError(f"Duplicate material/solver pair {key}")
        case[key] = run
    if not cases:
        raise ValueError("No long-window material pairs found")
    for name, case in cases.items():
        settings = controls.get(name, {})
        high, low = material_pairs(settings)
        if not set(high+low).issubset(case):
            raise ValueError(f"{name} requires two solvers at both material settings")
        records, _ = check_inputs([case[k] for k in high+low], shared_inlets=True)
        for left, right in (records[:2], records[2:]):
            if left["arm"] == right["arm"] and left["case_sha256"] != right["case_sha256"]:
                raise ValueError(f"Different fingerprints for the shared arm {left['arm']}")
        for record in records:
            if settings and record["case_sha256"] != settings["arms"][record["arm"]]["case_sha256"]:
                raise ValueError(f"Input differs from registered {name} {record['arm']}")
        for index, solver in enumerate(("sphipc_cuda", "jeske23")):
            field = settings.get("single_variable", {}).get(solver)
            if field:
                bundles = [case[k]/"case_bundle" for k in (high[index], low[index])]
                verify_controls(bundles, high[index][0], [field], ("solids_sha256", "initial_liquid_sha256"))
        pairs = {"same_visc_high__ours_vs_jeske": high, "same_visc_low__ours_vs_jeske": low,
                 "same_solver_ours__high_vs_low": (high[0], low[0]), "same_solver_jeske__high_vs_low": (high[1], low[1])}
        for label, keys in pairs.items():
            inlet_runs = [case[(arm, "jeske23")] for arm in settings.get("inlet_controls", [])] if keys == high else []
            publish_comparison([case[k] for k in keys], out/name.removeprefix("jeske_")/label, data, inlet_runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("phase", "comparison", "curves", "endpoint", "matrix"))
    parser.add_argument("--out", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--runs", type=Path, nargs="+")
    source.add_argument("--from-index", type=Path)
    parser.add_argument("--data", type=Path, help="Measured endpoint CSVs for physical curves and dual-view long-window plates")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    source_runs = args.runs or [args.from_index.parent/r["run"] for r in read_json(args.from_index)]
    runs = [r.resolve() for r in source_runs]
    if args.mode == "matrix":
        if not args.data:
            parser.error("--data is required for matrix")
        material_matrix(runs, out, args.data)
        return
    if args.mode == "comparison":
        publish_comparison(runs, out, args.data)
        return
    check_inputs(runs)
    if args.mode == "phase":
        phase_plates(runs, out)
        return
    if args.mode == "curves":
        if not args.data:
            parser.error("--data is required for curves")
        measured_curves(runs, out/"measured_curves.png", args.data)
        return
    endpoint_views(runs, out)


if __name__ == "__main__":
    main()
