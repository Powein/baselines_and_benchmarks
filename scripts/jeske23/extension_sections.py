"""Raw, paired outer-frame views for the chain and bell extensions."""
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle

from measure_jeske_alignment import write_table
from sphbench.io import read_json
from sphbench.probes import components
from sphbench.trajectory import Trajectory


INK = "#17364f"
WATER = "#056589"
MARKS = ("#8a4b13", "#7559a2", "#03765b")


def points_at(tr, ms):
    times = tr.t[tr.outer]
    i = np.argmin(abs(times-ms/1000))
    if abs(times[i]-ms/1000) > 1.e-12:
        raise ValueError(f"Missing outer endpoint at {ms} ms")
    f = tr.frame(tr.outer[i])
    return 1000*f.x[:tr.nf][f.active_fluid]


def cloud(ax, points, axes, xlim, ylim, size, *, alpha=.73):
    horizontal, vertical = ("XYZ".index(c) for c in axes)
    ax.scatter(points[:, horizontal], points[:, vertical], s=size, color=WATER, alpha=alpha, edgecolors="none")
    ax.set(xlim=xlim, ylim=ylim, aspect="equal")
    ax.set_axisbelow(True)
    ax.grid(color="#dbe6ed", lw=.55)
    ax.tick_params(labelsize=8, length=2, colors=INK)
    for spine in ax.spines.values():
        spine.set_color("#b4c8d4")


def mark(ax, y, j):
    ax.axhline(y, color=MARKS[j], lw=1, ls="--")
    ax.text(.03, y, "ABC"[j], va="center", transform=ax.get_yaxis_transform(),
            color=MARKS[j], weight="bold", fontsize=8,
            bbox=dict(facecolor="white", edgecolor="none", pad=.5))


def xz(ax, section, y, limit, size, j, annotation):
    cloud(ax, section, "XZ", (-limit, limit), (-limit, limit), size)
    ax.set_title(f"{'ABC'[j]}   ·   Y = {y:.2f} mm", color=MARKS[j], fontsize=10, weight="bold")
    ax.set_xlabel(annotation, color=INK, fontsize=8)


def chain_panel(fig, tr, run):
    points = points_at(tr, 216)
    case = read_json(run/"case_bundle/case.json")
    origin = 1000*case["probes"]["chain_sections"]["collision_y_m"]
    dx = 1000*tr.info["dx_m"]
    downstream = points[points[:, 1] < origin]
    if components(downstream, dx)[0] != 1:
        raise ValueError("This end-frame profile assumes one downstream component")
    bands = np.floor((origin-downstream[:, 1])/(3*dx)).astype(int)
    sections = [downstream[bands == k] for k in range(bands.max()+1)]
    widths = np.array([np.ptp(np.percentile(q[:, [0, 2]], [10, 90], axis=0), axis=0)+dx
                       if len(q) >= 12 else [np.nan, np.nan] for q in sections])
    # The registered depth identifies the second band of the first X-major run.
    depth = read_json(run/"summary.json")["final_orthogonal_depth_m"]
    first = round(1000*depth/(3*dx))-1
    stop = first
    while stop < len(sections) and widths[stop, 0] >= 1.5*widths[stop, 1]:
        stop += 1
    if stop < first+2:
        raise ValueError("Cannot recover registered X-major section")
    heights = origin-(np.arange(len(sections))+.5)*3*dx
    cuts = (np.nanargmax(widths[:first, 1]), np.argmin(abs(heights+63.)),
            first+np.argmax(widths[first:stop, 0]))
    grid = fig.add_gridspec(3, 3, width_ratios=[1, 1, 1.45])
    views = [fig.add_subplot(grid[:, i]) for i in range(2)]
    for ax, axes in zip(views, ("ZY", "XY")):
        cloud(ax, points, axes, (-16, 16), (-164, 5), 1.2, alpha=.45)
        ax.set_title(axes+" projection", fontsize=10, color=INK)
        ax.set_xlabel(axes[0]+" (mm)", fontsize=9)
    views[0].set_ylabel("Y (mm)", fontsize=9)
    rows = []
    for j, k in enumerate(cuts):
        y = heights[k]
        wx, wz = widths[k]
        for ax in views:
            mark(ax, y, j)
        xz(fig.add_subplot(grid[j, -1]), sections[k], y, 13, 4.5, j, f"X × Z    {wx:.2f} × {wz:.2f} mm")
        rows.append(dict(t_ms=216, section="ABC"[j], y_mm=y, width_x_mm=wx, width_z_mm=wz,
                         points=len(sections[k]), band_count=stop-first if j == 2 else None,
                         within_dx_of_z0=int((abs(sections[k][:, 2]) <= dx).sum())))
    return rows


def bell_panel(fig, tr, run):
    dx = tr.info["dx_m"]*1000
    grid = fig.add_gridspec(3, 3, width_ratios=[1, 1, 1.2])
    views = [fig.add_subplot(grid[:2, i]) for i in range(2)] + [fig.add_subplot(grid[2, :2])]
    rows = []
    for j, (ms, y, bottom, top) in enumerate([(240, -115, -142, 6), (336, -115, -142, 6),
                                             (336, -300, -336, -255)]):
        points = points_at(tr, ms)
        section = points[abs(points[:, 1]-y) <= dx]
        radius = np.hypot(section[:, 0], section[:, 2])
        count = int((radius <= dx).sum())
        ax = views[j]
        cloud(ax, points[abs(points[:, 2]) <= dx], "XY", (-23, 23), (bottom, top), 4)
        ax.set_title(f"{ms} ms"+("    ·    tip" if j == 2 else ""), color=INK, fontsize=10)
        ax.set_xlabel("X (mm)", fontsize=9)
        if j != 1:
            ax.set_ylabel("Y (mm)", fontsize=9)
        mark(ax, y, j)
        section_ax = fig.add_subplot(grid[j, -1])
        xz(section_ax, section, y, 18, 5, j, f"Within Δx    {count} / {len(radius)}")
        section_ax.add_patch(Circle((0, 0), dx, ec=MARKS[j], fill=False, lw=.8))
        rows.append(dict(t_ms=ms, section="ABC"[j], y_mm=y, points=len(section), within_dx_of_axis=count,
                         min_radius_mm=radius.min(), median_radius_mm=np.median(radius),
                         section_components=components(section, dx)[0],
                         occupied_sectors=len(np.unique(np.floor(12*np.arctan2(section[:, 2], section[:, 0])
                                                                  /np.pi).astype(int) % 24))))
    return rows


def pair_sections(runs, records, out):
    rows, files = [], []
    for case, resolution, draw, title in (
            ("jeske_fluid_chain", "standard", chain_panel, "Fluid chain    /    216 ms    /    projections and XZ sections"),
            ("jeske_water_bell", "base", bell_panel, "Opposed jets    /    XY and XZ sections    /    ±1.2 mm")):
        pair = {r["solver"]: (run, r) for run, r in zip(runs, records, strict=True)
                if r["case"] == case and r["resolution"] == resolution}
        if len(pair) != 2 or len({r["sha256"] for _, r in pair.values()}) != 1:
            raise ValueError(f"Need both solvers on identical {case} input")
        fig = Figure(figsize=(12, 8), layout="constrained")
        fig.suptitle(title, color=INK, fontsize=15, weight="bold")
        clock = None
        for panel, (solver, name) in zip(fig.subfigures(1, 2), (("jeske23", "Jeske23"), ("sphipc_cuda", "CUDA"))):
            run, record = pair[solver]
            tr = Trajectory(run/"standard_trajectory")
            if clock is not None:
                np.testing.assert_allclose(clock, tr.t[tr.outer], atol=1.e-12, rtol=0)
            clock = tr.t[tr.outer]
            panel.suptitle(name, fontsize=13, color=INK)
            rows.extend(dict(case=case, solver=solver, run=record["run_id"], **row) for row in draw(panel, tr, run))
        files.append(case+"_sections.png")
        fig.savefig(out/files[-1], dpi=175)
    files.append("sections.csv")
    write_table(out/files[-1], rows)
    return files
