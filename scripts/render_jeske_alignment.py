"""Publish fixed-clock views of a viscosity scan or a cross-material comparison."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sphbench.io import csv_rows, fingerprint, read_json, save_json
from sphbench.ir import validate
from sphbench.trajectory import Trajectory
from sphbench.visuals import Panels, render
from summarize_jeske23 import relative, verify_movie


def check_inputs(runs):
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


def endpoint_views(runs, out):
    vmax = max(read_json(run/"summary.json")["max_speed_m_s"] for run in runs)
    panels = [Panels(run, vmax) for run in runs]
    fig, axes = plt.subplots(2, len(runs), figsize=(3*len(runs), 6.2), squeeze=False, layout="constrained")
    for col, panel in enumerate(panels):
        f = panel.tr.frame(-1)
        for row, view in enumerate(("slice_xy", "iso")):
            ax = axes[row, col]
            panel.draw(ax, f, view, panel.vis["bounds_m"], label=False)
            if col == 0:
                ax.set_ylabel(f"{view} (mm)")
        axes[0, col].set_title(panel.label, fontsize=9)
    fig.suptitle(f"{panels[0].case} at {panels[0].tr.t[-1]*1000:.0f} ms")
    fig.savefig(out/"endpoint_views.png", dpi=150)
    plt.close(fig)


def measured_curves(runs, out, data):
    sphere = "sphere" in read_json(runs[0]/"summary.json")["case"]
    table = "sphere_endpoints.csv" if sphere else "bell_endpoints.csv"
    rows = list(csv_rows(data/table))
    fields = ([("min_band", 100, "Least-covered band (%)"), ("covered_surface_fraction", 100, "Projected sphere area (%)"),
               ("shell_n", 1, "Particles within 2 Δx"), ("shell_speed_median", 1, "Median shell speed (m/s)")] if sphere else
              [("impact_core_y_m", 1000, "Jet core interface y (mm)"), ("annulus_radius_m", 1000, "Annulus radius (mm)"),
               ("outer_gap_fraction", 100, "Uncovered outer annulus (%)"), ("detached", 100, "Detached outer particles (%)")])
    fig, axes = plt.subplots(2, 2, figsize=(9.3, 6.0), layout="constrained")
    for run in runs:
        s = read_json(run/"summary.json")
        selected = [r for r in rows if r["run_id"] == run.name]
        if not selected:
            raise ValueError(f"Missing endpoint measurements for {run}")
        for ax, (key, scale, ylabel) in zip(axes.flat, fields, strict=True):
            if key == "detached":
                vals = [int(r["detached_free_n"])/int(r["free_n"]) if int(r["free_n"]) else np.nan for r in selected]
            else:
                vals = [float(r[key]) if r[key] else np.nan for r in selected]
            ax.plot([1000*float(r["t_s"]) for r in selected], np.asarray(vals)*scale, linewidth=1.45,
                    label=f"{s['solver'].replace('sphipc_cuda','CUDA')}  {s['arm']}")
            ax.set(xlabel="Physical time (ms)", ylabel=ylabel)
            ax.grid(alpha=.2)
    axes[0, 0].legend(fontsize=7)
    fig.savefig(out/"measured_curves.png", dpi=140)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("phase", "comparison", "curves", "endpoint"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--runs", type=Path, nargs="+", required=True)
    parser.add_argument("--data", type=Path, help="Directory containing the measured endpoint CSVs (curves mode)")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    runs = [r.resolve() for r in args.runs]
    records, binaries = check_inputs(runs)
    if args.mode == "phase":
        phase_plates(runs, out)
        return
    if args.mode == "curves":
        if not args.data:
            parser.error("--data is required for curves")
        measured_curves(runs, out, args.data)
        return
    endpoint_views(runs, out)
    if args.mode == "endpoint":
        return
    render(runs, out, comparison=True)
    for record, run in zip(records, runs, strict=True):
        record["path"] = relative(run, out)
    save_json(out/"comparison_manifest.json", dict(runs=records, solver_sha256=binaries,
              video="comparison_side_by_side.mp4"))
    save_json(out/"video_check.json", verify_movie(out, out))


if __name__ == "__main__":
    main()
