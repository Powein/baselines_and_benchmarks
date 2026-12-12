"""Trace apparent crossings in the crown and drop videos back to 3D particle centres."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from sphbench.io import read_json, save_json, sha256
from sphbench.trajectory import Trajectory


INK, COOL, WARM = "#112e46", "#087ea8", "#c5411b"


def load_batch(batch):
    gallery = batch / "compare"
    comparison = read_json(gallery / "comparison_manifest.json")
    runs = {}
    for entry in comparison["runs"]:
        run = gallery / entry["path"]
        status = read_json(run / "summary.json")
        meta = read_json(run / "run_meta.json")
        if (status["status"] != "completed" or meta["solver"] != "sphipc_cuda"
                or entry["case_sha256"] != meta["case_sha256"] or not read_json(run / "audit.json")["passed"]):
            raise ValueError(f"Expected an audited native trajectory in {run}")
        runs[entry["arm"]] = Trajectory(run / "standard_trajectory")
    return runs


def floor_check(x, time, floor, rim, radius):
    """Intersect every downward segment with the plane of the base, in millimetres."""
    y = x[:, :, 1]
    r = np.hypot(x[:, :, 0], x[:, :, 2])
    below = y < floor
    escaped = np.maximum.accumulate((r > radius) & (y > rim), axis=0)
    i, slots = np.nonzero(~below[:-1] & below[1:])
    a, b = x[i, slots], x[i+1, slots]
    frac = (floor - a[:, 1]) / (b[:, 1] - a[:, 1])
    hit = a + (b-a) * frac[:, None]
    hit_r = np.hypot(hit[:, 0], hit[:, 2])
    # The circumscribed disk contains the entire polygonal floor. A point in
    # that disk would warrant checking the triangles before drawing conclusions.
    return dict(final_below=int(below[-1].sum()), below_without_prior_rim=int((below & ~escaped).any(axis=0).sum()),
                downward_crossings=len(hit), unique_slots=len(np.unique(slots)),
                inside_floor_disk=int((hit_r <= radius).sum()),
                min_crossing_radius_mm=float(hit_r.min()) if len(hit) else None,
                first_crossing_s=float((time[i] + np.diff(time)[i] * frac).min()) if len(hit) else None)


def axis_style(ax):
    ax.set_aspect("equal")
    ax.set_facecolor("#f4f8fa")
    ax.tick_params(labelsize=8, length=2, colors="#486177")
    for side in ax.spines.values():
        side.set_color("#c5d6df")


def crown(runs, output):
    fig, axes = plt.subplots(2, 4, figsize=(11, 7), sharex=True, sharey=True)
    fig.subplots_adjust(left=.07, right=.985, top=.82, bottom=.11, wspace=.08, hspace=.14)
    fig.text(.066, .945, "Crown  /  How liquid reaches the underside of the cup",
             fontsize=16, color=INK, weight="bold")
    fig.text(.066, .896, "Radial projection · mm      |      Orange tracks particles below the base at 84 ms. "
             "Blue shows all other particles.", fontsize=10, color=INK)
    rows = {"standard_water": (0, "Water"), "low_gamma": (1, "Low γ")}
    records = {}
    for arm, tr in runs.items():
        cup = tr.data["x_ref"][tr.nf:] * 1000
        radius = np.hypot(cup[:, 0], cup[:, 2]).max()
        floor, rim = cup[:, 1].min(), cup[:, 1].max()
        pos = tr.data["x"][:, :tr.nf] * 1000
        records[arm] = floor_check(pos, tr.t, floor, rim, radius)
        if arm not in rows:
            continue
        row, label = rows[arm]
        below = pos[-1, :, 1] < floor
        for col, ms in enumerate((15.5, 40.25, 66, 84)):
            i, = np.flatnonzero(np.isclose(tr.t * 1000, ms, atol=1e-8, rtol=0))
            x, y, z = pos[i].T
            ax = axes[row, col]
            axis_style(ax)
            ax.set(xlim=(-1, 34), ylim=(-21, 22))
            for keep, color in ((~below, COOL), (below, WARM)):
                ax.scatter(np.hypot(x[keep], z[keep]), y[keep], c=color, s=1.5, lw=0, alpha=.55)
            ax.plot([0, radius, radius], [floor, floor, rim], color=INK, lw=2)
            if not row:
                ax.set_title(f"{ms:g} ms", fontsize=11, color=INK, weight="bold")
            if not col:
                ax.set_ylabel(f"{label}   /   Y (mm)", color=INK)
    fig.text(.53, .035, "Radial distance from the cup axis (mm)", ha="center", fontsize=10, color=INK)
    fig.savefig(output, dpi=155)
    plt.close(fig)
    return records


def pad_check(x, low, high):
    """Compare orthographic overlap with membership in a fixed axis-aligned solid."""
    inside = (x > low) & (x < high)
    projected = inside[:, :, 0] & inside[:, :, 1]
    return projected, projected & inside[:, :, 2]


def impact(tr, output):
    pos = tr.data["x"][:, :tr.nf] * 1000
    pad = tr.data["x_ref"][tr.nf:] * 1000
    low, high = pad.min(axis=0), pad.max(axis=0)
    if not tr.data["fixed"][tr.nf:].all():
        raise ValueError("The box test requires a fixed pad")
    projected, inside = pad_check(pos, low, high)
    i, = np.flatnonzero(np.isclose(tr.t, .027875, atol=1e-12, rtol=0))
    marker = projected[i]
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.7), gridspec_kw={"width_ratios": [1, 1, 1.05]})
    fig.subplots_adjust(left=.055, right=.98, top=.76, bottom=.14, wspace=.32)
    fig.text(.05, .91, "Impact  /  A side view can hide the depth of a particle",
             fontsize=16, color=INK, weight="bold")
    fig.text(.05, .84, f"Zero tension · {tr.t[i]*1000:g} ms      |      "
             f"Orange marks {marker.sum()} centres overlapping the pad in XY. "
             f"{inside[i].sum()} inside the pad.", fontsize=10, color=INK)
    for ax, u, v, span, label in (
            (axes[0], 0, 1, (-6, 6, -8, 2), "Side"),
            (axes[1], 0, 2, (-8, 8, -8, 8), "Top  /  near field"),
            (axes[2], 0, 2, (-31, 31, -31, 31), "Top  /  full field")):
        axis_style(ax)
        ax.set(xlim=span[:2], ylim=span[2:], xlabel="X (mm)", ylabel="XYZ"[v]+" (mm)")
        ax.set_title(label, color=INK, fontsize=10, weight="bold")
        ax.add_patch(Rectangle((low[u], low[v]), high[u]-low[u], high[v]-low[v],
                               fc="#dbe4eb", ec=INK, lw=1.2))
        for keep, color in ((~marker, COOL), (marker, WARM)):
            ax.scatter(pos[i, keep, u], pos[i, keep, v], s=5 if ax != axes[2] else 2.5, c=color, lw=0, alpha=.82)
    fig.savefig(output, dpi=155)
    plt.close(fig)
    return dict(frame=int(i), time_s=float(tr.t[i]), side_overlap=int(marker.sum()),
                min_abs_depth_mm=float(np.abs(pos[i, marker, 2]).min()), inside_at_frame=int(inside[i].sum()),
                inside_over_all_frames=int(inside.sum()), total_endpoints=len(tr.t))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--crown", type=Path, required=True, help="84 ms crown batch with compare/")
    parser.add_argument("--impact", type=Path, required=True, help="72 ms base impact batch with compare/")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cup, pad = args.out / "crown_radial.png", args.out / "pad_views.png"
    result = dict(crown=crown(load_batch(args.crown), cup),
                  impact=impact(load_batch(args.impact)["no_surface_tension"], pad),
                  batches=[args.crown.name, args.impact.name], sha256={p.name: sha256(p) for p in (cup, pad)})
    save_json(args.out / "projection_checks.json", result)


if __name__ == "__main__":
    main()
