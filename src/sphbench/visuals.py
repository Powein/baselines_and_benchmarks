"""Headless orthographic views. All panels in a comparison share the same camera and clock."""
import csv
from itertools import islice, product
import math

import imageio_ffmpeg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection, PolyCollection
from matplotlib.colors import to_rgba
import numpy as np

from .io import csv_rows, read_json
from .trajectory import Trajectory

BASIS = {
    "xy": np.eye(3),
    "xz": np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]),
    "iso": np.array([[.707107, 0, -.707107], [-.288675, .912871, -.288675], [.645497, .408248, .645497]]),
}
VIEW_NAMES = {"xy": "Side · XY", "xz": "Top · XZ", "iso": "Oblique"}


class Panels:
    def __init__(self, run):
        self.tr = Trajectory(run / "standard_trajectory")
        info, data = self.tr.info, self.tr.data
        self.label = f"{info['arm_id']} / {read_json(run / 'run_meta.json')['solver']}"
        self.case = f"{info['case_id']}  ·  {info['resolution']}"
        self.vis = info["visualization"]
        colors = self.vis.get("body_colors", {})
        palette = np.array([to_rgba(colors.get(g["name"], "#2185a8" if g["kind"] == "fluid" else "#bc8859"))
                            for g in info["groups"]])
        self.tri_colors = palette[data["body_id"][data["tri"][:, 0]]]
        self.fluid_colors = palette[data["body_id"][:self.tr.nf]]

    def draw(self, ax, frame, view, bounds, label=True):
        ax.clear()
        basis = BASIS[view]
        corners = np.asarray(list(product(*np.asarray(bounds).T))) @ basis.T * 1000
        ax.set(xlim=(corners[:, 0].min(), corners[:, 0].max()), ylim=(corners[:, 1].min(), corners[:, 1].max()),
               aspect="equal", facecolor="#f4f7f7")
        ax.tick_params(length=2, labelsize=6, colors="#5a6971", pad=1)
        for spine in ax.spines.values():
            spine.set_color("#c4cfd2")
        xyz = (frame.x @ basis.T) * 1000
        tri, nf = self.tr.data["tri"], self.tr.nf
        ids = np.flatnonzero(frame.active_fluid)
        # Interleave depth-sorted patches and particles so foreground faces can occlude a drop.
        face_depth = xyz[tri, 2].mean(axis=1)
        depths = np.r_[face_depth, xyz[ids, 2]]
        order = np.argsort(depths, kind="stable")
        for layer in np.array_split(order, min(8, max(1, len(order)))):
            triangles = layer[layer < len(tri)]
            particles = ids[layer[layer >= len(tri)] - len(tri)]
            if len(triangles):
                ax.add_collection(PolyCollection(xyz[tri[triangles], :2], facecolors=self.tri_colors[triangles],
                                                 edgecolors="#664b38", linewidths=.3, alpha=.72, zorder=2))
            if len(particles):
                diameter = self.tr.info["dx_m"] * 1000 * .78
                circles = EllipseCollection([diameter], [diameter], [0], units="xy",
                                            offsets=xyz[particles, :2], offset_transform=ax.transData,
                                            facecolors=self.fluid_colors[particles], edgecolors="#124b66", linewidths=.45,
                                            zorder=2)
                ax.add_collection(circles)
        if label:
            ax.set_xlabel(f"{VIEW_NAMES[view]}  ·  mm", fontsize=8, color="#34464f", labelpad=2)
        ax.text(.025, .96, f"{frame.t_s*1000:.3g} ms   |   {len(ids)}/{nf} active", transform=ax.transAxes,
                va="top", fontsize=7, color="#233d49", bbox=dict(facecolor="white", alpha=.85, edgecolor="none", pad=2))


def curves(runs, out):
    fig, axes = plt.subplots(3, 1, figsize=(7.6, 5.6), sharex=True, layout="constrained")
    fields = [("max_speed_m_s", "Peak speed (m/s)"), ("min_collision_det_F", "Min. collision det F"),
              ("active_mass_kg", "Active liquid mass (kg)")]
    for run in runs:
        count = read_json(run / "standard_trajectory/index.json")["frames"]
        block_size = max(1, math.ceil(count / 1000))
        points = {key: [] for key, _ in fields}
        stream = csv_rows(run / "metrics.csv")
        while block := list(islice(stream, block_size)):
            for key, _ in fields:
                samples = [(float(r["t_s"])*1000, float(r[key])) for r in block if r[key]]
                if samples:
                    low = min(samples, key=lambda p: p[1])
                    high = max(samples, key=lambda p: p[1])
                    points[key].extend(sorted({samples[0], low, high, samples[-1]}))
        info = read_json(run / "summary.json")
        for ax, (key, ylabel) in zip(axes, fields):
            t, values = zip(*points[key]) if points[key] else ([], [])
            ax.plot(t, values, label=f"{info['arm']} / {info['solver']}", linewidth=1.5)
            ax.set_ylabel(ylabel, fontsize=9)
            ax.grid(alpha=.2)
            ax.ticklabel_format(axis="y", useOffset=False)
    axes[0].legend(fontsize=8)
    axes[-1].set_xlabel("Physical time (ms)")
    fig.savefig(out, dpi=125)
    plt.close(fig)


def render(runs, output, comparison=False):
    output.mkdir(exist_ok=True)
    panels = [Panels(run) for run in runs]
    first = panels[0]
    bounds, views = first.vis["bounds_m"], first.vis["views"]
    if not views or any(v not in BASIS for v in views):
        raise ValueError("Supported orthographic views: xy, xz, iso")
    end = min(float(p.tr.t[-1]) for p in panels)
    keytimes = sorted({0., end, *(float(t) for t in first.vis["keyframe_times_s"] if 0 < t < end)})
    rows = [(p, views[0]) for p in panels] if comparison else [(first, v) for v in views]
    fig, axes = plt.subplots(len(rows), len(keytimes), squeeze=False, figsize=(2.55*len(keytimes), 2.25*len(rows)+.5),
                             layout="constrained")
    fig.suptitle(f"{first.case}    |    " + ("Synchronized comparison" if comparison else first.label), fontsize=12)
    for row, (p, view) in zip(axes, rows):
        for ax, t in zip(row, keytimes):
            p.draw(ax, p.tr.at_time(t), view, bounds)
        row[0].set_ylabel(p.label if comparison else VIEW_NAMES[view], fontsize=8)
    fig.savefig(output / ("comparison_keyframes.png" if comparison else "keyframes_sheet.png"), dpi=125)
    plt.close(fig)

    tracks = [(p, views[0]) for p in panels] if comparison else rows
    fig, axes = plt.subplots(1, len(tracks), squeeze=False, figsize=(3.2*len(tracks), 3.2), dpi=100)
    fig.subplots_adjust(left=.055, right=.985, top=.84, bottom=.16, wspace=.24)
    fig.suptitle(first.case, fontsize=11)
    frames = min(int(first.vis.get("max_preview_frames", 180)), max(len(p.tr.outer) for p in panels))
    if frames < 1:
        raise ValueError("Preview requires at least one frame")
    video = output / ("comparison_side_by_side.mp4" if comparison else "preview.mp4")
    encoder = imageio_ffmpeg.write_frames(str(video), fig.canvas.get_width_height(), fps=first.vis["preview_fps"],
                                          codec="libx264", pix_fmt_out="yuv420p", macro_block_size=2, ffmpeg_log_level="error")
    try:
        encoder.send(None)
        for t in np.linspace(0, end, frames):
            for ax, (p, view) in zip(axes[0], tracks):
                p.draw(ax, p.tr.at_time(t), view, bounds)
                ax.set_title(p.label, fontsize=8)
            fig.canvas.draw()
            encoder.send(np.ascontiguousarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3]))
    finally:
        encoder.close()
        plt.close(fig)
    if not video.is_file() or video.stat().st_size == 0:
        raise RuntimeError(f"FFmpeg did not produce {video}")
    curves(runs, output / ("comparison_curves.png" if comparison else "curves.png"))
    return output


def compare(suite):
    manifest = read_json(suite / "suite_manifest.json")
    runs = [suite / record["path"] for record in manifest["runs"]]
    expected = len(manifest["definition"]["arms"]) * len(manifest["solvers"])
    if (not runs or len(runs) != expected or manifest["status"] not in ("running", "completed") or
            any(record.get("status", "completed") != "completed" for record in manifest["runs"])):
        raise ValueError("Comparison requires all requested arms and solvers to complete")
    output = suite / "compare"
    output.mkdir(exist_ok=True)
    summaries = [read_json(r / "summary.json") for r in runs]
    if any(s["status"] != "completed" for s in summaries):
        raise ValueError("A comparison run is incomplete")
    keys = [k for k in summaries[0] if k != "unavailable"]
    with (output / "comparison_table.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(keys)
        for s in summaries:
            writer.writerow(["N/A" if s.get(k) is None else s[k] for k in keys])
    with (output / "comparison_table.md").open("w", encoding="utf-8") as f:
        f.write("| " + " | ".join(keys) + " |\n| " + " | ".join(["---"]*len(keys)) + " |\n")
        for s in summaries:
            f.write("| " + " | ".join("N/A" if s.get(k) is None else str(s[k]) for k in keys) + " |\n")
    return render(runs, output, comparison=True)
