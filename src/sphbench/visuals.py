"""Headless orthographic views. All panels in a comparison share the same camera and clock."""
import csv
from itertools import groupby, islice, product
import math
import os
from pathlib import Path
import tempfile

import imageio_ffmpeg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection, LineCollection, PolyCollection
from matplotlib.colors import Normalize, to_rgba
from matplotlib.lines import Line2D
import numpy as np

from .io import csv_rows, fingerprint, read_json, save_json
from .ir import validate
from .probes import comparison_columns
from .probes_group1 import OWNERS
from .trajectory import Trajectory

BASIS = {
    "xy": np.eye(3),
    "slice_xy": np.eye(3),
    "yz": np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]]),
    "xz": np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]),
    "iso": np.array([[.707107, 0, -.707107], [-.288675, .912871, -.288675], [.645497, .408248, .645497]]),
}
VIEW_NAMES = {"xy": "Side · XY", "xz": "Top · XZ", "iso": "Oblique", "yz": "Front · YZ",
              "slice_xy": "Section · XY"}
GROUP_COLORS = ("#1976af", "#e37722", "#35945e", "#9b62aa", "#c4445b")
OWNER_COLORS = ("#848c94", "#1b77b0", "#e88427", "#7250a1", "#508e65", "#20828c", "#b09035", "#ab5581")


def _section_segments(x, tri, z, dx):
    """Intersect triangles with a horizontal-in-depth plane, keeping boundaries of coplanar patches."""
    height = x[:,2]-z
    height[np.abs(height) <= max(1e-14, dx*1e-9)] = 0.
    d = height[tri]
    crossing = np.flatnonzero((d.min(axis=1) < 0) & (d.max(axis=1) > 0))
    a = tri[crossing]
    b = np.roll(a,-1,axis=1)
    cut = (height[a] < 0) != (height[b] < 0)
    a, b = a[cut], b[cut]
    weight = height[a]/(height[a]-height[b])
    segments = (x[a]+weight[:,None]*(x[b]-x[a])).reshape(-1,2,3)

    adjacent = np.roll(tri,-1,axis=1)
    on_plane = (d == 0) & (height[adjacent] == 0)
    if not np.any(on_plane):
        return segments, crossing
    faces, _ = np.nonzero(on_plane)
    edges = np.sort(np.column_stack((tri[on_plane], adjacent[on_plane])), axis=1)
    unique, first, inverse, count = np.unique(edges,axis=0,return_index=True,return_inverse=True,return_counts=True)
    touches_nonplanar = np.bincount(inverse.ravel(), weights=np.any(d[faces] != 0,axis=1)) > 0
    keep = (count == 1) | touches_nonplanar
    return np.concatenate((segments, x[unique[keep]])), np.r_[crossing, faces[first[keep]]]

# Each figure shows the measurements behind the comparison in the panels above.
PROBE_CURVES = dict(
    flotation=[("bead_com_y_m", "Bead centre (m)"), ("floor_gap_m", "Bed clearance (m)"),
               ("meniscus_depression_m", "Depression (m)"), ("water_lift_N", "Vertical force (N)")],
    drop_impact=[("spread_factor", "Spread D / D₀"), ("min_pad_gap_m", "Pad gap (m)"),
                 ("center_y_m", "Drop centre (m)"), ("pad_deflection_m", "Pad sag (m)")],
    oscillating_drop=[("axial_ratio", "Axial ratio a / b"), ("quadrupole", "(a − b) / R"),
                      ("kinetic_energy_J", "Kinetic energy (J)"), ("liquid_gas_energy_J", "Surface energy (J)")],
    clumping=[("tip_gap_m", "Tip gap (m)"), ("closing_angle_deg", "Closure angle (deg)"),
              ("bridge_mass_kg", "Bridge mass (mg)"), ("ss_active_terms", "Active IPC terms")],
    dam_baffle=[("tip_dx_m", "Tip Δx (m)"), ("tip_dy_m", "Tip Δy (m)"),
                ("near_baffle_mass_kg", "Near baffle (kg)"), ("elevated_baffle_mass_kg", "Elevated (kg)")],
    pickup=[("block_lift_m", "Block rise (m)"), ("axial_strain", "Axial strain"),
            ("pull_off_force_N", "Pull-off load (N)"), ("plate_kg", "Plate mass (kg)")],
    sessile=[("apparent_angle_deg","Apparent angle (deg)"), ("drop_height_m","Drop height (m)"), ("spread_radius_m","Footprint radius (m)")],
    capillary=[("rise_m","Relative rise (m)"), ("meniscus_wall_minus_center_m","Wall minus centre (m)"), ("jurin_ratio","Rise / Jurin height")],
    cube=[("sphericity","Hull sphericity"), ("central_virial_pressure_Pa","Central virial (Pa)"), ("shell_to_core_density_ratio","Shell / core density")],
    coalescence=[("neck_radius_m","Neck radius (m)"), ("components","Components"), ("axis_ratio","Inertia axis ratio")],
    coating_swap=[("upper_kg","Upper-only mass (kg)"), ("lower_kg","Lower-only mass (kg)"), ("bridge_kg","Bridge mass (kg)")],
    crown=[("crown_height_m","Crown height (m)"), ("crown_radius_m","Crown radius (m)"), ("liquid_kinetic_energy_J","Liquid KE (J)")],
    sphere=[("equator_wet_fraction","Equatorial wet fraction"), ("lower_wet_fraction","Lower wet fraction"), ("separation_angle_deg","Wet extent (deg)")],
    sheet=[("sheet_width_m","Merged width (m)"), ("sheet_rms_thickness_m","Normal RMS (m)"), ("merged_downstream_fraction","Mixed fraction downstream")],
    chain_sections=[("sheet_width_m", "Sheet width (m)"), ("chain_leaves", "Alternating leaves"),
                    ("orthogonal_depth_m", "Second leaf depth (m)")],
    bell=[("bell_radius_m","Sheet radius (m)"), ("lower_ring_radius_m","Lower ring radius (m)"), ("closure_fraction","Closure fraction")],
    armadillo_jet=[("ear_deflection_m","Ear displacement (mm)"), ("wet_area_fraction","Wetted area (%)"),
                   ("attached_mass_kg","Liquid near skin (mg)"), ("axial_fluid_impulse_Ns","Axial impulse (mN·s)")],
    armadillo_lift=[("isolated_drop_mass_kg","Isolated hanging liquid (mg)"),
                    ("residual_mass_kg","Retained after breakup (mg)"), ("tip_sag_m","Tip sag (mm)"),
                    ("bath_bridge","Bath bridge present")],
    ball_collision=[("axial_compression","Axial compression (%)"), ("relative_velocity_m_s","Relative velocity (m/s)"),
                    ("bridge_mass_kg","Interfacial bridge mass (mg)")],
    sponge_squeeze=[("pore_water_kg", "Water inside dome (mg)"), ("below_rack_water_kg", "Below rack (mg)"),
                    ("well_water_kg", "In central well (mg)"), ("rain_pore_drained_kg", "Rain-end pore water drained (mg)"),
                    ("sponge_compression", "Compression (%)"),
                    ("duck_com_lift_m", "Duck COM lift (mm)")],
    opposed_bell=[("annulus_radius_m","Widest ring (m)"), ("lower_annulus_radius_m","Lower ring (m)"),
                  ("annulus_return_fraction","Radial contraction"), ("bell_throat_radius_m", "Throat radius (m)"),
                  ("bell_axis_fill_y_m", "Filled core Y (m)")])

CURVE_SCALES = dict(ear_deflection_m=1000, wet_area_fraction=100, attached_mass_kg=1e6,
                    axial_fluid_impulse_Ns=1000, residual_mass_kg=1e6, isolated_drop_mass_kg=1e6,
                    tip_sag_m=1000, axial_compression=100, bridge_mass_kg=1e6,
                    pore_water_kg=1e6, below_rack_water_kg=1e6, well_water_kg=1e6,
                    rain_pore_drained_kg=1e6, sponge_compression=100, duck_com_lift_m=1000)

EQUILIBRIUM_CURVES = {
    "apparent_angle_deg": ("ba_apparent_angle_deg", "Bashforth–Adams"),
    "rise_m": ("jurin_height_m", "Jurin"),
    "central_virial_pressure_Pa": ("laplace_pressure_Pa", "Laplace"),
}


class Panels:
    def __init__(self, run, speed_max):
        self.tr = Trajectory(run / "standard_trajectory")
        info, data = self.tr.info, self.tr.data
        meta = read_json(run / "run_meta.json")
        self.solver = meta["solver"]
        solver = meta["solver"].removeprefix("sphipc_").upper()
        self.label = f"{info['arm_id'].replace('_',' ').capitalize()}  ·  {solver}"
        self.case = f"{info['case_id'].replace('_',' ').capitalize()}  ·  {info['resolution']}"
        self.vis = info["visualization"]
        case = read_json(run / "case_bundle/case.json")
        self.partial_target_s = None
        if meta.get("status") == "partial":
            self.partial_target_s = sum(s["duration_s"] for s in case["stages"])
            self.case += f"   |   Partial {self.tr.t[-1]*1000:.2f} / {self.partial_target_s*1000:g} ms"
        self.rho0 = case["physics"]["rho0"]
        colors = dict(tank="#7c9ab0", cup="#7c9ab0", tube="#7598ac", rim="#89a3ad")
        fluid_groups = [g for g in info["groups"] if g["kind"] == "fluid"]
        colors.update({g["name"]: GROUP_COLORS[i % len(GROUP_COLORS)] for i,g in enumerate(fluid_groups)})
        colors.update(self.vis.get("body_colors", {}))
        opacity = dict(tank=.09, cup=.09, tube=.12, rim=.1)
        opacity.update(self.vis.get("body_opacity", {}))
        palette = np.array([to_rgba(colors.get(g["name"], "#2185a8" if g["kind"] == "fluid" else "#bc8859"))
                            for g in info["groups"]])
        solid_ids = data["body_id"][data["tri"][:, 0]]
        self.tri_colors = palette[solid_ids]
        for coating, color in self.vis.get("coating_colors", {}).items():
            self.tri_colors[data["surface_material"] == int(coating)] = to_rgba(color)
        self.tri_colors[:,3] = np.asarray([opacity.get(g["name"], .72) for g in info["groups"]])[solid_ids]
        self.edges = self.tri_colors.copy()
        self.edges[:, :3] *= .65
        self.fluid_colors = palette[data["body_id"][:self.tr.nf]]
        self.group_legend = {g["name"]: colors[g["name"]] for g in fluid_groups}
        self.ranges = {"density": self.vis.get("density_ratio_range", [.65, 1.15]),
                       "speed": self.vis.get("speed_range_m_s", [0, speed_max])}
        self.colormaps = {"density": "viridis", "speed": "plasma"}
        defaults = [dict(field="max_speed_m_s", label="Peak speed", unit=" m/s")]
        for name in case["probes"]:
            if name in PROBE_CURVES:
                key, label = PROBE_CURVES[name][0]
                defaults = [dict(field=key, label=label)]
                break
        self.overlay = self.vis.get("overlay", defaults)
        self.values = {opt["field"]: [] for opt in self.overlay}
        if self.values:
            for row in csv_rows(run/"metrics.csv"):
                for field, values in self.values.items():
                    values.append(float(row[field]) if row[field] else None)
            if any(len(values) != len(self.tr.t) for values in self.values.values()):
                raise ValueError("Overlay metrics and trajectory frame counts differ")
        self.owner = None
        self.owner_legend = {}
        if "owner" in {self.mode(v) for v in self.vis["views"]}:
            path = run / "coating_owner.npy"
            if not path.is_file():
                raise ValueError(f"Measure {run} to produce per-frame ownership")
            self.owner = np.load(path, mmap_mode="r", allow_pickle=False)
            if self.owner.shape != (len(self.tr.t), self.tr.nf):
                raise ValueError("Ownership array and trajectory dimensions differ")
            present = {0,1,2,3}
            for row in self.owner:
                present.update(np.unique(row))
            self.owner_legend = {name.replace("_", " + "): color for i,(name,color) in enumerate(zip(OWNERS,OWNER_COLORS))
                                 if i in present}

    def mode(self, view):
        return self.vis.get("view_colors", {}).get(view, self.vis.get("color_by", "group"))

    def colors(self, mode, frame, index):
        if mode == "group":
            return self.fluid_colors
        if mode == "owner":
            palette = np.asarray([to_rgba(c) for c in (*OWNER_COLORS, "#a9adb0")])
            return palette[np.minimum(self.owner[index], len(OWNER_COLORS))]
        if mode == "density":
            values = frame.rho/self.rho0 if frame.rho is not None else None
        else:
            values = np.linalg.norm(frame.v[:self.tr.nf], axis=1) if frame.v is not None else None
        if values is None:
            values = np.full(self.tr.nf, np.nan)
        cmap = plt.colormaps[self.colormaps[mode]].with_extremes(bad="#a9adb0")
        return cmap(Normalize(*self.ranges[mode], clip=True)(values))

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
        active = np.flatnonzero(frame.active_fluid)
        ids = active
        index = min(len(self.tr.t)-1, np.searchsorted(self.tr.t, frame.t_s+1e-14, side="right")-1)
        colors = self.colors(self.mode(view), frame, index)
        if view == "slice_xy":
            z = self.vis.get("slice_z_m", 0.)
            width = self.vis.get("slice_half_width_dx", 1.)*self.tr.info["dx_m"]
            ids = active[np.abs(frame.x[active, 2]-z) <= width]
            if len(tri):
                lines, faces = _section_segments(frame.x, tri, z, self.tr.info["dx_m"])
                ax.add_collection(LineCollection(lines[:, :, :2]*1000, colors=self.edges[faces,:3],
                                                 linewidths=1.35, zorder=3))
            tri = tri[:0]
        # Interleave depth-sorted patches and particles so foreground faces can occlude a drop.
        face_depth = xyz[tri, 2].mean(axis=1)
        face_colors, edge_colors = self.tri_colors, self.edges
        opaque = face_colors[:len(tri), 3] == 1.
        if opaque.any():
            # Single-sided studio light in camera coordinates makes folds in an opaque skin legible.
            facet = xyz[tri[opaque]]
            normals = np.cross(facet[:,1]-facet[:,0], facet[:,2]-facet[:,0])
            lambert = (normals @ [-.36,.48,.80])/np.maximum(np.linalg.norm(normals,axis=1), 1e-30)
            shade = .50 + .50*np.clip(lambert, 0., 1.)
            face_colors, edge_colors = face_colors.copy(), edge_colors.copy()
            face_colors[opaque,:3] *= shade[:,None]
            edge_colors[opaque,:3] = face_colors[opaque,:3]
        depths = np.r_[face_depth, xyz[ids, 2]]
        order = np.argsort(depths, kind="stable")
        diameter = self.tr.info["dx_m"] * 1000 * .78
        marker_points = diameter/np.ptp(ax.get_xlim()) * ax.bbox.width * 72/ax.figure.dpi
        stroke = min(.20, .12*marker_points)
        for layer in np.array_split(order, min(24 if opaque.any() else 8, max(1, len(order)))):
            triangles = layer[layer < len(tri)]
            particles = ids[layer[layer >= len(tri)] - len(tri)]
            if len(triangles):
                ax.add_collection(PolyCollection(xyz[tri[triangles], :2], facecolors=face_colors[triangles],
                                                 edgecolors=edge_colors[triangles], linewidths=.3, zorder=2))
            if len(particles):
                particle_edges = colors[particles].copy()
                particle_edges[:,:3] *= .60
                circles = EllipseCollection([diameter], [diameter], [0], units="xy",
                                            offsets=xyz[particles, :2], offset_transform=ax.transData,
                                            facecolors=colors[particles], edgecolors=particle_edges, linewidths=stroke,
                                            zorder=2)
                ax.add_collection(circles)
        if label:
            parts = [f"{frame.t_s*1000:.2f} ms", f"{len(active):,} active"]
            if view == "slice_xy":
                parts.append(f"{len(ids):,} in slice")
            parts2 = []
            for opt in self.overlay:
                val = self.values[opt["field"]][index]
                unit = str(opt.get("unit") or "").strip()
                suffix = {"deg":"°", "%":"%", "":""}.get(unit, f" {unit}")
                value = "—" if val is None else f"{val*opt.get('scale',1):.3g}{suffix}"
                parts2.append(f"{opt.get('label',opt['field'])} {value}")
            ax.set_xlabel("   ·   ".join(parts) + ("\n" + "   ·   ".join(parts2) if parts2 else ""),
                          fontsize=8, color="#34464f", labelpad=3)


def curves(runs, out):
    fields = [("max_speed_m_s", "Peak speed (m/s)"), ("min_collision_det_F", "Min. collision det F"),
              ("active_mass_kg", "Active liquid mass (kg)")]
    probes = read_json(runs[0] / "case_bundle/case.json")["probes"]
    for name in (["chain_sections"] if "chain_sections" in probes else probes):
        if name in PROBE_CURVES:
            fields = PROBE_CURVES[name]
            break
    fig, axes = plt.subplots(len(fields), 1, figsize=(7.6, 1.6*len(fields)+.8), sharex=True, layout="constrained")
    for run in runs:
        count = read_json(run / "standard_trajectory/index.json")["frames"]
        block_size = max(1, math.ceil(count / 1000))
        points = {key: [] for key, _ in fields}
        stream = csv_rows(run / "metrics.csv")
        while block := list(islice(stream, block_size)):
            for key, _ in fields:
                for available, rows in groupby(block, lambda r: r.get(key) not in (None, "")):
                    if not available:
                        points[key].append((float(next(rows)["t_s"])*1000, np.nan))
                        continue
                    scale = CURVE_SCALES.get(key, 1)
                    segment = [(float(r["t_s"])*1000, float(r[key])*scale) for r in rows]
                    low = min(segment, key=lambda p: p[1])
                    high = max(segment, key=lambda p: p[1])
                    points[key].extend(sorted({segment[0], low, high, segment[-1]}))
        info = read_json(run / "summary.json")
        for ax, (key, ylabel) in zip(axes, fields):
            t, values = zip(*points[key]) if points[key] else ([], [])
            line, = ax.plot(t, values, label=f"{info['arm']} / {info['solver']}", linewidth=1.5,
                            drawstyle="steps-post" if key == "bath_bridge" else "default")
            if key in EQUILIBRIUM_CURVES:
                reference, name = EQUILIBRIUM_CURVES[key]
                value = info.get("final_" + reference)
                if value is not None:
                    ax.axhline(value, color=line.get_color(), linestyle="--", linewidth=1, alpha=.8)
                    ax.set_title(f"Dashed lines show {name} equilibrium", loc="right", fontsize=8, color="#566874")
            ax.set_ylabel(ylabel, fontsize=9)
            ax.grid(alpha=.2)
            ax.ticklabel_format(axis="y", useOffset=False)
    # Keep the legend outside the data, including the release peak at t=0.
    axes[0].legend(fontsize=8, ncols=2 if len(runs) > 1 else 1,
                   loc="lower center", bbox_to_anchor=(.5, 1.19), frameon=False)
    for ax in axes:
        ax.relim()
        ax.margins(y=.07)
        if not any(np.isfinite(line.get_ydata()).any() for line in ax.lines):
            ax.text(.5,.5,"No resolved samples in this window", transform=ax.transAxes, ha="center", color="#566874")
    axes[-1].set_xlabel("Physical time (ms)")
    fig.savefig(out, dpi=125)
    plt.close(fig)


def _legend(fig, tracks):
    handles, labels, scales = [], [], {}
    for panel, view in tracks:
        mode = panel.mode(view)
        if mode in panel.ranges:
            scales[mode] = panel
        else:
            entries = panel.group_legend if mode == "group" else panel.owner_legend
            for name, color in entries.items():
                if name not in labels:
                    handles.append(Line2D([], [], marker="o", linestyle="", color=color, markersize=6))
                    labels.append(name)
    w, h = fig.get_size_inches()
    if handles:
        fig.legend(handles, labels, loc="lower center", ncol=min(len(handles), max(4, int(w))),
                   bbox_to_anchor=(.5,.03/h), frameon=False, fontsize=8, columnspacing=1.)
    if scales:
        width = min(.32, 2.7/w)
        for i, (mode, panel) in enumerate(scales.items()):
            x = (i+.5)/len(scales)
            y = (.57 if handles else .32)/h
            axis = fig.add_axes([x-width/2, y, width, .08/h])
            mapping = plt.cm.ScalarMappable(Normalize(*panel.ranges[mode]), cmap=panel.colormaps[mode])
            bar = fig.colorbar(mapping, cax=axis, orientation="horizontal", extend="both")
            axis.tick_params(labelsize=7, pad=1, length=2)
            bar.set_label(("Density  ρ/ρ₀" if mode == "density" else "Speed  (m/s)")+"    ·    grey = unavailable",
                          fontsize=8, labelpad=1)
            axis.xaxis.set_label_position("top")


def _playback_times(panels, end):
    vis = panels[0].vis
    clocks = [p.tr.t[p.tr.outer] for p in panels]
    clocks = [t[t <= end+1e-14] for t in clocks]
    limit = round(vis.get("preview_fps", 24)*vis.get("playback_s", 5.))
    frames = min(max(2, limit), int(vis.get("max_preview_frames", max(2,limit))), *(len(t) for t in clocks))
    if frames < 1:
        raise ValueError("Preview requires a real outer frame")
    times = clocks[0]
    if (np.isclose(times[-1], end, rtol=0, atol=1e-14)
            and all(len(t) == len(times) and np.allclose(t,times,rtol=0,atol=1e-14) for t in clocks[1:])):
        return np.minimum(end, times[np.rint(np.linspace(0,len(times)-1,frames)).astype(int)])
    return np.linspace(0., end, frames)


def _camera_bounds(panels, end, *, fixed_bounds=False):
    bounds = np.array(panels[0].vis["bounds_m"], dtype=float)
    if not fixed_bounds and panels[0].vis.get("fit_active", True):
        for p in panels:
            margin = p.tr.info["dx_m"]
            for i in range(np.searchsorted(p.tr.t,end+1e-14,side="right")):
                x = p.tr.data["x"][i,:p.tr.nf]
                if "active_fluid" in p.tr.data:
                    x = x[p.tr.data["active_fluid"][i].astype(bool)]
                if len(x):
                    bounds[0] = np.minimum(bounds[0], x.min(axis=0)-margin)
                    bounds[1] = np.maximum(bounds[1], x.max(axis=0)+margin)
    return bounds


def _wide_views(bounds, views):
    # Project the box extents in the same bases as Panels.draw.
    spans = np.array([np.abs(BASIS[v][:2]) @ (bounds[1]-bounds[0]) for v in views])
    return bool(len(spans) and np.all(spans[:, 0] >= 3*spans[:, 1]))


def _solid_detail(panels, views, time_s, out):
    """One real outer frame per arm, with a common crop around their volumetric solids."""
    frames, extents = [], []
    for panel in panels:
        tr = panel.tr
        matches = tr.outer[np.isclose(tr.t[tr.outer], time_s, rtol=0., atol=1e-14)]
        if len(matches) != 1:
            raise ValueError("Detail time must be a recorded outer frame in every comparison arm")
        nodes = np.unique(tr.data["tet"])
        if not len(nodes):
            raise ValueError("Solid detail requires a tetrahedral body in every comparison arm")
        frame = tr.frame(matches[0])
        xyz = frame.x[nodes]
        frames.append(frame)
        extents.append([xyz.min(axis=0), xyz.max(axis=0)])
    lo, hi = np.min(extents, axis=0)[0], np.max(extents, axis=0)[1]
    margin = max(.14 * max(hi-lo), 3 * max(p.tr.info["dx_m"] for p in panels))
    bounds = np.stack((lo-margin, hi+margin))

    fig, axes = plt.subplots(len(views), len(panels), squeeze=False,
                             figsize=(4.25*len(panels)+.55, 3.6*len(views)+1.0))
    h = fig.get_size_inches()[1]
    fig.subplots_adjust(left=.045, right=.985, top=1-.72/h, bottom=.84/h, hspace=.45, wspace=.12)
    fig.suptitle(f"{panels[0].case}    |    {1000*time_s:g} ms    |    Solid detail · common scale",
                 y=1-.12/h, fontsize=14)
    for row, view in zip(axes, views):
        for ax, panel, frame in zip(row, panels, frames):
            panel.draw(ax, frame, view, bounds)
            ax.set_title(panel.label, fontsize=10)
        row[0].set_ylabel(f"{VIEW_NAMES[view]} · mm", fontsize=9)
    _legend(fig, [(p,v) for v in views for p in panels])
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return dict(file=out.name, time_s=time_s, bounds_m=bounds.tolist(), views=list(views))


def render(runs, output, comparison=False, *, dual_view_keyframes=False, detail_time_s=None,
           fixed_bounds=False, curve_writer=curves):
    output.mkdir(parents=True, exist_ok=True)
    speed_max = max([1e-9]+[read_json(run/"summary.json").get("max_speed_m_s") or 0. for run in runs])
    panels = [Panels(run, speed_max) for run in runs]
    first = panels[0]
    views = first.vis["views"]
    if not views or any(v not in BASIS for v in views):
        raise ValueError(f"Invalid views; choose from {', '.join(BASIS)}")
    detail = (_solid_detail(panels, views, detail_time_s, output/"comparison_detail.png")
              if detail_time_s is not None else None)
    end = min(float(p.tr.t[-1]) for p in panels)
    bounds = _camera_bounds(panels, end, fixed_bounds=fixed_bounds)
    times = _playback_times(panels, end)
    keytimes = sorted({0., end, *(float(t) for t in first.vis.get("keyframe_times_s", []) if 0 < t < end-1e-14)})
    if first.partial_target_s is not None or len(keytimes) < min(5, len(times)):
        keytimes = times[np.rint(np.linspace(0,len(times)-1,min(6,len(times)))).astype(int)]
    comparison_views = first.vis.get("comparison_views", views[:1])
    sheet_views = first.vis.get("comparison_views", views) if dual_view_keyframes else views[:1]
    rows = [(p, v) for v in sheet_views for p in panels] if comparison else [(first, v) for v in views]
    wide = comparison and _wide_views(bounds, comparison_views)
    h = (1.85 if wide and _wide_views(bounds, sheet_views) else 2.65)*len(rows)+1.35
    fig, axes = plt.subplots(len(rows), len(keytimes), squeeze=False, figsize=(max(10.8,2.65*len(keytimes)), h))
    fig.subplots_adjust(left=.035, right=.99, top=1-.60/h, bottom=1.15/h, hspace=.77, wspace=.16)
    scale = f"Δx {1000*first.tr.info['dx_m']:.3g} mm"
    title = f"{first.case}    |    {scale}    |    " + ("Synchronized comparison" if comparison else first.label)
    fig.suptitle(title, fontsize=11 if len(keytimes) < 4 else 13, y=1-.10/h)
    for row, (p, view) in zip(axes, rows):
        for ax, t in zip(row, keytimes):
            p.draw(ax, p.tr.at_time(t), view, bounds)
        row[0].set_title(p.label if comparison else VIEW_NAMES[view], loc="left", fontsize=9)
        row[0].set_ylabel(f"{VIEW_NAMES[view]} · mm", fontsize=8)
    _legend(fig, rows)
    fig.savefig(output / ("comparison_keyframes.png" if comparison else "keyframes_sheet.png"), dpi=125)
    plt.close(fig)

    tracks = [(p, v) for v in comparison_views for p in panels] if comparison else rows
    columns = len(panels) if comparison and len(comparison_views) > 1 else min(3, len(tracks))
    if wide and len(comparison_views) == 2:
        # Keep the section next to the full projection of the same arm.
        tracks = [(p, v) for p in panels for v in comparison_views]
        columns = 2
    nrows = math.ceil(len(tracks)/columns)
    h = (2.25 if wide else 3.20)*nrows+1.10
    width = max(5.4, (8.0 if wide else 4.28)*columns)
    fig, axes = plt.subplots(nrows, columns, squeeze=False, figsize=(width, h), dpi=100)
    fig.subplots_adjust(left=.055, right=.985, top=1-.65/h, bottom=1.00/h, hspace=.58, wspace=.18)
    for ax in list(axes.flat)[len(tracks):]:
        ax.set_visible(False)
    fig.suptitle(f"{first.case}    |    {scale}", fontsize=13, y=1-.11/h)
    _legend(fig, tracks)
    fps = first.vis.get("preview_fps", 24)
    video = output / ("comparison_side_by_side.mp4" if comparison else "preview.mp4")
    encoder = imageio_ffmpeg.write_frames(str(video), fig.canvas.get_width_height(), fps=fps,
                                          codec="libx264", pix_fmt_out="yuv420p", macro_block_size=2, ffmpeg_log_level="error")
    try:
        encoder.send(None)
        for t in times:
            for ax, (p, view) in zip(axes.flat, tracks):
                p.draw(ax, p.tr.at_time(t), view, bounds)
                ax.set_title(f"{p.label}    |    {VIEW_NAMES[view]} · mm", fontsize=9)
            fig.canvas.draw()
            encoder.send(np.ascontiguousarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3]))
    finally:
        encoder.close()
        plt.close(fig)
    if not video.is_file() or video.stat().st_size == 0:
        raise RuntimeError(f"FFmpeg did not produce {video}")
    curve_writer(runs, output / ("comparison_curves.png" if comparison else "curves.png"))
    playback = dict(video=video.name, fps=fps, time_s=times.tolist(), bounds_m=bounds.tolist(),
                    keyframes_s=list(keytimes), panels=[dict(arm=p.tr.info["arm_id"], solver=p.solver, view=v,
                                                           color=p.mode(v)) for p,v in tracks])
    if dual_view_keyframes:
        playback["keyframe_panels"] = [dict(arm=p.tr.info["arm_id"], solver=p.solver, view=v) for p,v in rows]
    if fixed_bounds:
        playback["fixed_bounds"] = True
    if detail is not None:
        playback["solid_detail"] = detail
    if first.partial_target_s is not None:
        playback.update(status="partial", target_time_s=first.partial_target_s)
    save_json(output/"playback.json", playback)
    return output


def _source_path(path, output):
    try:
        return Path(os.path.relpath(path,output)).as_posix()
    except ValueError:  # Separate drives have no relative path on Windows.
        return path.resolve().as_posix()


def compare(suite, *, runs=None, output=None, dual_view_keyframes=False, detail_time_s=None, fixed_bounds=False):
    manifest = read_json(suite / "suite_manifest.json")
    definition = manifest["definition"]
    if runs is None:
        records = manifest["runs"]
        expected = set(product(definition["arms"], manifest["solvers"]))
        unfinished = [r for r in records if r.get("status", "completed") != "completed"]
        budget_stop = manifest["status"] == "partial" and bool(unfinished) and all("timeout_s" in r for r in unfinished)
        if (len(records) != len(expected) or {(r["arm"],r["solver"]) for r in records} != expected or
                (not budget_stop and (manifest["status"] not in ("running", "completed") or unfinished))):
            raise ValueError("Comparison requires all requested arms and solvers to complete")
        omitted = {r["arm"] for r in unfinished}
        if definition["baseline_arm"] in omitted:
            raise ValueError("Comparison requires a complete baseline for each selected solver")
        runs = [suite / r["path"] for r in records if r["arm"] not in omitted]
    elif manifest["status"] != "verified" or not all(manifest.get("preflight", {}).get(a) for a in definition["arms"]):
        raise ValueError("Collecting runs requires a suite with successful native preflight and verified controls")
    output = output or suite / "compare"
    output.mkdir(parents=True, exist_ok=True)
    summaries = [read_json(r / "summary.json") for r in runs]
    versions, provenance, pairs = {}, [], set()
    for run, summary in zip(runs, summaries):
        arm, solver = summary["arm"], summary["solver"]
        if (run/"audit.json").is_file() and read_json(run/"audit.json").get("passed") is False:
            raise ValueError(f"A comparison run failed its independent geometry audit: {arm}")
        if (summary["status"] != "completed" or arm not in definition["arms"] or solver not in manifest["solvers"]
                or (arm,solver) in pairs):
            raise ValueError("A comparison run is incomplete, duplicated or outside the suite")
        actual = fingerprint(validate(run/"case_bundle"))
        meta = read_json(run/"run_meta.json")
        reference = validate(suite/"bundles"/arm)
        if (meta["status"] != "completed" or meta["solver"] != solver or summary["case"] != definition["case_id"]
                or summary["resolution"] != definition["resolution"] or actual != meta["case_sha256"]
                or actual != fingerprint(reference)):
            raise ValueError(f"Run differs from verified input for {arm}")
        target = sum(s["duration_s"] for s in reference["stages"])
        recorded = np.load(run/"standard_trajectory/t_s.npy", mmap_mode="r", allow_pickle=False)
        if not len(recorded) or not np.allclose([recorded[-1],summary["final_time_s"]], target, rtol=1e-12, atol=1e-14):
            raise ValueError(f"Recorded trajectory does not cover the verified physical window for {arm}")
        version = meta["solver_version"].get("executable_sha256")
        if versions.setdefault(solver,version) != version:
            raise ValueError("Solver executable differs across comparison arms")
        pairs.add((arm,solver))
        provenance.append(dict(arm=arm, solver=solver, path=_source_path(run,output), case_sha256=actual))
    arms = {a for a,_ in pairs}
    if definition["baseline_arm"] not in arms or len(pairs) != len(arms)*len(versions):
        raise ValueError("Comparison needs the baseline and matched arms for each selected solver")
    comparison_columns(read_json(runs[0]/"case_bundle/case.json"), summaries)
    with tempfile.TemporaryDirectory(dir=output) as temp:
        staged = Path(temp)
        _comparison_tables(staged, definition, summaries)
        render(runs, staged, comparison=True, dual_view_keyframes=dual_view_keyframes,
               detail_time_s=detail_time_s, fixed_bounds=fixed_bounds)
        save_json(staged/"comparison_manifest.json", dict(suite=_source_path(suite,output), runs=provenance,
                  solver_sha256=versions, omitted_arms=[a for a in definition["arms"] if a not in arms],
                  omitted_solvers=[s for s in manifest["solvers"] if s not in versions],
                  video="comparison_side_by_side.mp4"))
        for item in sorted(staged.iterdir(), key=lambda p: p.name == "comparison_manifest.json"):
            item.replace(output/item.name)
    return output


def _comparison_tables(output, definition, summaries):
    keys = list(dict.fromkeys(k for s in summaries for k in s if k != "unavailable"))
    with (output / "comparison_table.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(keys)
        for s in summaries:
            writer.writerow(["N/A" if s.get(k) is None else s[k] for k in keys])
    with (output / "comparison_table.md").open("w", encoding="utf-8") as f:
        f.write(f"# {definition['case_id']} · {definition['resolution']}\n\n")
        f.write("[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · "
                "[Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)\n")
        for start in range(0, len(summaries), 5):
            group = summaries[start:start+5]
            headers = [f"{s['arm']} · {s['solver']}" for s in group]
            f.write("\n| Metric | " + " | ".join(headers) + " |\n|" + "---|"*(1+len(group)) + "\n")
            for key in keys:
                if key in ("case","arm","solver","resolution"):
                    continue
                values = [s.get(key) for s in group]
                cells = ["N/A" if v is None else str(v) for v in values]
                f.write(f"| `{key}` | " + " | ".join(cells) + " |\n")
