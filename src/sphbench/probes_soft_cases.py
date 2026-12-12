"""Material measurements for the strip, dam-break and pick-up benchmarks."""
import numpy as np
from scipy.signal import find_peaks
from scipy.spatial import cKDTree

from .io import csv_rows
from .probes import components
from .probes_group3 import _body, _skin_faces


def _inner_edge_gap(a, b):
    """Closest distance between two ordered, piecewise-linear free edges."""
    # For two segments the minimizer is an endpoint projection, or the interior
    # stationary point of the distance squared for two non-parallel lines.
    def dot(x, y):
        return (x*y).sum(axis=-1)

    def point_line(x, y):
        delta = x[:, None] - y[:-1]
        v = np.diff(y, axis=0)
        t = np.clip(dot(delta, v)/dot(v, v), 0., 1.)
        return np.linalg.norm(delta - t[..., None]*v, axis=-1).min()

    distance = min(point_line(a, b), point_line(b, a))
    u, v = np.diff(a, axis=0)[:, None], np.diff(b, axis=0)
    w = b[None, :-1] - a[:-1, None]
    n = np.cross(u, v)
    d = dot(n, n)
    s, t = dot(np.cross(w, v), n), dot(np.cross(w, u), n)
    inside = (d > 0) & (0 < s) & (s < d) & (0 < t) & (t < d)
    if inside.any():
        distance = min(distance, (np.abs(dot(w, n)[inside])/np.sqrt(d[inside])).min())
    return distance


def _owners(p, f, bodies):
    """One material bit per body touched anywhere on a liquid component."""
    x, mass = p.fluid(f)
    tree = cKDTree(x)
    count, labels = components(x, p.dx)
    flags = np.zeros(count, dtype=np.uint8)
    for bit, name in enumerate(bodies):
        _, faces, _ = _body(p, name)
        near = _skin_faces(x, tree, f.x[faces], .95*p.dx) >= 0
        flags[labels[near]] |= 1 << bit
    return x, mass, flags[labels]


def _solid_contacts(p, f):
    """Use native counts at matched accepted endpoints, never infer IPC from a gap."""
    if p.run is None:
        return None
    if "contacts" not in p.state:
        path = p.run / "native_raw" / p.case["stages"][0]["name"] / "steps.csv"
        p.state["contacts"] = list(csv_rows(path)) if path.is_file() else None
    rows = p.state["contacts"]
    if rows is None or p.index == 0:
        return None
    row = rows[p.index-1]
    if not np.isclose(float(row["time_end_s"]), f.t_s, rtol=1e-12, atol=1e-14):
        raise ValueError("Strip contact trace and accepted physical clock differ")
    return int(row["ss_active_terms"])


def clumping(p, f, opt):
    edges, angles, bends = [], [], []
    for side, name in zip((1., -1.), opt["bodies"], strict=True):
        nodes, _, ref = _body(p, name)
        pos = f.x[nodes]
        tip, root = ref[:, 1] == ref[:, 1].min(), ref[:, 1] == ref[:, 1].max()
        edge = tip & np.isclose(side*ref[:, 0], (side*ref[:, 0]).max(), atol=1e-14, rtol=0)
        edges.append(pos[edge][np.argsort(ref[edge, 2])])
        chord = pos[tip].mean(axis=0) - pos[root].mean(axis=0)
        angles.append(np.degrees(np.arctan2(side*chord[0], -chord[1])))
        bends.append(np.max(np.abs(pos[:, 0] - ref[:, 0])))
    gap = _inner_edge_gap(*edges)
    _, mass, owner = _owners(p, f, opt["bodies"])
    active = _solid_contacts(p, f)
    p.summary["minimum_tip_gap_m"] = min(gap, p.summary.get("minimum_tip_gap_m", gap))
    p.peak("peak_bend_m", max(bends))
    p.peak("peak_ss_active_terms", active)
    if active:
        p.summary.setdefault("first_ss_contact_s", f.t_s)
        p.state.setdefault("contact_start", f.t_s)
    else:
        p.state.pop("contact_start", None)
    return dict(tip_gap_m=gap, closing_angle_deg=sum(angles), max_bend_m=max(bends),
                ss_active_terms=active, contact_span_s=f.t_s-p.state.get("contact_start", f.t_s)
                if active is not None else None, bridge_mass_kg=mass[owner == 3].sum(),
                attached_mass_kg=mass[owner != 0].sum())


def dam_baffle(p, f, opt):
    nodes, faces, ref = _body(p, opt["body"])
    tip = ref[:, 1] == ref[:, 1].max()
    shift = (f.x[nodes][tip]-ref[tip]).mean(axis=0)
    x, mass = p.fluid(f)
    nearest = _skin_faces(x, cKDTree(x), f.x[faces], 1.25*p.dx)
    near = nearest >= 0
    # Exclude the first layer above the column's ideal uniform-depth level.
    elevated = x[:, 1] > opt["mean_depth_m"] + p.dx
    if near.any():
        p.summary.setdefault("first_baffle_wetting_s", f.t_s)
    p.peak("peak_baffle_wet_mass_kg", mass[near & elevated].sum())
    p.peak("peak_baffle_deflection_m", abs(shift[0]))
    if shift[0] > p.summary.get("max_downstream_m", 0.):
        p.summary.update(max_downstream_m=shift[0], max_downstream_s=f.t_s)
    history = p.state.setdefault("tip_history", [])
    history.append((f.t_s, shift[0]))
    if p.index == len(p.tr.t)-1:
        time, displacement = np.asarray(history).T
        # Suppress small recirculation ripples. No complete return is inferred
        # from a rising terminal frame or a stationary rigid wall.
        prominence = .1*np.max(np.abs(displacement))
        peaks = find_peaks(displacement, height=0., prominence=prominence)[0]
        if len(peaks):
            first = peaks[0]
            troughs = find_peaks(-displacement, prominence=prominence)[0]
            after = troughs[troughs > first]
            p.summary.update(first_peak_s=time[first], first_peak_dx_m=displacement[first])
            if len(after):
                p.summary.update(first_rebound_s=time[after[0]], first_rebound_dx_m=displacement[after[0]])
            if len(peaks) > 1:
                p.summary["peak_to_peak_period_s"] = time[peaks[1]]-time[first]
    # The bottom is fixed. Check each accepted chord for a particle crossing
    # the centre plane through the physical slit, excluding side bypass.
    previous = p.state.get("previous", x)
    lo, hi = ref.min(axis=0), ref.max(axis=0)
    middle = (lo[0]+hi[0])/2
    mask = (previous[:, 0] < middle) != (x[:, 0] < middle)
    a, b = previous[mask], x[mask]
    fraction = (middle-a[:, 0])/(b[:, 0]-a[:, 0])
    cross = a + fraction[:, None]*(b-a)
    slit = (cross[:, 1] < lo[1]) & (lo[2] <= cross[:, 2]) & (cross[:, 2] <= hi[2])
    p.state["previous"] = x
    p.summary["foot_slit_crossings"] = p.summary.get("foot_slit_crossings", 0) + int(slit.sum())
    return dict(tip_dx_m=shift[0], tip_dy_m=shift[1], near_baffle_mass_kg=mass[near].sum(),
                elevated_baffle_mass_kg=mass[near & elevated].sum(), slit_crossings=int(slit.sum()))


def pickup(p, f, opt):
    lower, upper, floor = opt["bodies"]
    nodes, _, ref = _body(p, lower)
    pos = f.x[nodes]
    dy = np.average(pos[:, 1]-ref[:, 1], weights=p.tr.data["mass"][nodes])
    top, bottom = ref[:, 1] == ref[:, 1].max(), ref[:, 1] == ref[:, 1].min()
    strain = (pos[top, 1].mean()-pos[bottom, 1].mean())/np.ptp(ref[:, 1])-1.
    x, mass, owner = _owners(p, f, (lower, upper, floor))
    # 0/1/2/3 are free, block, plate, bridge. Keep floor combinations separate
    # rather than count any shared component twice.
    inventory = np.bincount(owner, weights=mass, minlength=8)
    connected = (owner & 3) == 3
    neck = None
    if connected.any():
        p.state["last_connected_s"] = f.t_s
        p.summary.update(break_last_connected_s=None, break_first_separated_s=None)
        plate_nodes, _, _ = _body(p, upper)
        lo, hi = pos[:, 1].max(), f.x[plate_nodes, 1].min()
        bins = int(np.floor((hi-lo)/p.dx))
        if bins >= 3:
            volume, edges = np.histogram(x[connected, 1], bins=bins, range=(lo, hi),
                                         weights=mass[connected]/p.case["physics"]["rho0"])
            neck = np.sqrt(np.min(volume[1:-1]/np.diff(edges)[1:-1])/np.pi)
    elif "last_connected_s" in p.state:
        p.summary.update(break_last_connected_s=p.state.pop("last_connected_s"), break_first_separated_s=f.t_s)
    force = None
    if f.wall_force_N is not None:
        plate_id = next(g["id"] for g in p.case["groups"] if g["name"] == upper)
        reaction = f.wall_force_N[plate_id, 1]
        if np.isfinite(reaction):
            force = -reaction
    p.peak("peak_lift_m", dy)
    p.peak("peak_axial_strain", strain)
    p.peak("peak_pull_off_force_N", force)
    p.peak("max_partition_error_kg", abs(mass.sum()-inventory.sum()))
    return dict(block_lift_m=dy, axial_strain=strain, block_bottom_y_m=pos[:, 1].min(),
                pull_off_force_N=force, bridge_connected=int(connected.any()), bridge_neck_radius_m=neck,
                free_kg=inventory[0], block_kg=inventory[1], plate_kg=inventory[2], bridge_kg=inventory[3],
                floor_kg=inventory[4], block_floor_kg=inventory[5], plate_floor_kg=inventory[6],
                bridge_floor_kg=inventory[7])
