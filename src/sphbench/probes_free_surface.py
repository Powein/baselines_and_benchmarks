"""Free-surface modes and wet impact probes for the small analytical geometries."""
import numpy as np
from scipy.signal import find_peaks
from scipy.spatial import cKDTree
from trimesh.triangles import closest_point

from .drop_physics import _kernel
from .probes import components
from .probes_group3 import _body


def _surface_energy(x, mass, physics):
    """Free liquid only. Reconstruct the normalized SPH deficit on the accepted pose."""
    gamma = physics["surface_tension"]
    if not gamma:
        return 0.
    dx, ratio = physics["diameter"], physics["surface_support_ratio"]
    support, volume = ratio*dx, mass/physics["rho0"]
    n = int(np.ceil(ratio))
    lattice = np.indices((2*n+1,)*3)-n
    normalization = dx**3 * _kernel(dx*np.linalg.norm(lattice, axis=0), support).sum()
    i, j = cKDTree(x).query_pairs(support, output_type="ndarray").T
    w = _kernel(np.linalg.norm(x[i]-x[j], axis=1), support)
    count = (volume*_kernel(0., support)
             + np.bincount(i, weights=w*volume[j], minlength=len(x))
             + np.bincount(j, weights=w*volume[i], minlength=len(x)))
    deficit = np.maximum(0., 1.-physics["surface_deficit_deadzone"]-count/normalization)
    eps = physics["surface_smoothing"]
    return gamma*physics["surface_area_scale"]/dx * np.dot(volume, np.hypot(deficit, eps)-eps)


def _cycles(times, mode):
    """Count resolved prolate / oblate / prolate excursions, independent of theory."""
    q = np.asarray(mode)
    peaks = find_peaks(q, prominence=.01)[0]
    crests = [0] if q[0] > 0 else []
    for idx in peaks:
        if q[idx] <= 0:
            continue
        if not crests or np.min(q[crests[-1]:idx]) < 0:
            crests.append(idx)
        elif q[idx] > q[crests[-1]] and crests[-1] != 0:
            crests[-1] = idx
    return [(times[b]-times[a], q[b]/q[a]) for a, b in zip(crests, crests[1:])]


def oscillating_drop(p, f, opt):
    x, mass = p.fluid(f)
    physics = p.case["physics"]
    rho, gamma = physics["rho0"], physics["surface_tension"]
    radius = (3*mass.sum()/(4*np.pi*rho))**(1/3)
    centered = x - np.average(x, axis=0, weights=mass)
    # Preserve the release axis through reversal. Sorting eigenvalues doubles the frequency.
    variance = np.average(centered**2, axis=0, weights=mass)
    a, b = np.sqrt(5*variance[0]), np.sqrt(5*variance[1:].mean())
    q = (a-b)/radius
    mode = p.state.setdefault("mode", [])
    mode.append(q)
    period = 2*np.pi*np.sqrt(rho*radius**3/(8*gamma)) if gamma else None
    if len(mode) == len(p.tr.t):
        cycles = _cycles(p.tr.t, mode)
        measured = np.mean([t for t, _ in cycles]) if cycles else None
        p.summary.update(resolved_cycles=len(cycles), measured_period_s=measured,
                         period_ratio=measured/period if period and measured else None)
        for k, (duration, retention) in enumerate(cycles, 1):
            p.summary[f"cycle_{k}_period_s"] = duration
            p.summary[f"cycle_{k}_amplitude_ratio"] = retention
    return dict(axial_radius_m=a, transverse_radius_m=b, axial_ratio=a/b, quadrupole=q,
                moment_volume_ratio=a*b*b/radius**3, rayleigh_period_s=period,
                liquid_gas_energy_J=_surface_energy(x, mass, physics))


def _surface_gap(x, triangles, dx):
    """Minimum centre-to-triangle distance. A vertex gives a conservative search bound."""
    tree = cKDTree(x)
    centers = triangles.mean(axis=1)
    radii = np.linalg.norm(triangles-centers[:, None], axis=2).max(axis=1)
    bound = tree.query(triangles[:, 0])[0].min()
    hits = tree.query_ball_point(centers, radii+bound+dx*1e-10)
    faces = np.repeat(np.arange(len(triangles)), [len(h) for h in hits])
    ids = np.concatenate(hits).astype(int)
    local = (triangles[faces]-x[ids, None])/dx
    return dx*np.linalg.norm(closest_point(local, np.zeros((len(ids), 3))), axis=1).min()


def drop_impact(p, f, opt):
    x, mass = p.fluid(f)
    nodes, tri, ref = _body(p, "pad")
    center = np.average(x, weights=mass, axis=0)
    vy = np.average(f.v[:p.tr.nf, 1][f.active_fluid], weights=mass) if f.v is not None else None
    # Use the current material surface for distance. Exclude radial run-off from lift-off.
    gap = _surface_gap(x, f.x[tri], p.dx)
    mid = np.argmin(np.linalg.norm(ref, axis=1))
    bend = ref[mid, 1] - f.x[nodes][mid, 1]
    radial = np.linalg.norm((x-center)[:, [0, 2]], axis=1).max() + .5*p.dx
    spread = radial/opt["radius_m"]
    n, _ = components(x, p.dx)
    p.peak("max_spread_factor", spread)
    p.peak("max_pad_deflection_m", bend)
    if gap <= p.dx:
        p.summary.setdefault("impact_s", f.t_s)
        p.state["last_contact_s"] = f.t_s
    touched = "impact_s" in p.summary
    # A one-spacing gap can still transmit stress through the wetting stencil.
    support = max(2., p.case["physics"]["surface_support_ratio"])*p.dx
    raised = touched and n == 1 and gap > p.dx and x[:, 1].min() > f.x[nodes][:, 1].max()
    intact = raised and gap > support
    if raised:
        p.summary.setdefault("first_one_dx_gap_s", f.t_s)
        p.peak("max_intact_gap_m", gap)
    previous = p.state.get("previous")
    turnover = (previous is not None and vy is not None and previous[1] is not None
                and previous[1] > 0 >= vy)
    if touched and "first_recoil_peak_s" not in p.summary:
        if vy is not None:
            p.peak("first_recoil_speed_m_s", max(0., vy))
        if turnover:
            p.summary.update(first_recoil_peak_s=previous[0], first_recoil_peak_y_m=previous[2])
    if intact and vy is not None and vy > 0 and "lift_off_s" not in p.summary:
        p.summary.update(lift_off_s=f.t_s, last_contact_s=p.state["last_contact_s"],
                         contact_duration_s=p.state["last_contact_s"]-p.summary["impact_s"],
                         takeoff_speed_m_s=vy, vertical_recovery_ratio=(vy/opt["speed_m_s"])**2)
    if "lift_off_s" in p.summary and "return_to_support_s" not in p.summary:
        if intact:
            p.peak("max_rebound_com_m", center[1])
            p.peak("max_rebound_gap_m", gap)
            if turnover:
                p.summary.setdefault("apex_s", previous[0])
        else:
            p.summary["return_to_support_s"] = f.t_s
    p.state["previous"] = (f.t_s, vy, center[1])
    return dict(spread_radius_m=radial, spread_factor=spread, center_y_m=center[1], center_vy_m_s=vy,
                min_pad_gap_m=gap, pad_deflection_m=bend, connected_components=n,
                raised_one_dx=int(raised), detached_intact=int(intact))


def _ring_top(y, radius, sector, lower, upper):
    """Median column top eliminates the leverage of isolated crests and satellites."""
    within = (radius >= lower) & (radius < upper)
    heights = np.full(16, -np.inf)
    np.maximum.at(heights, sector[within], y[within])
    valid = heights[np.isfinite(heights)]
    return np.median(valid) if len(valid) > 8 else None


def flotation(p, f, opt):
    nodes, _, _ = _body(p, "bead")
    weights, pos = p.tr.data["mass"][nodes], f.x[nodes]
    center = np.average(pos, axis=0, weights=weights)
    bottom = pos[:, 1].min()
    clearance = bottom-opt["floor_y_m"]
    r = opt["radius_m"]
    x, _ = p.fluid(f)
    u, w = x[:, 0]-center[0], x[:, 2]-center[2]
    radius = np.hypot(u, w)
    sector = np.floor(np.arctan2(u, w)*8/np.pi).astype(int) % 16
    near = _ring_top(x[:, 1], radius, sector, r, r+1.5*p.dx)
    far = _ring_top(x[:, 1], radius, sector, 2*r, 2.6*r)
    depression = far-near if near is not None and far is not None else None
    load = None
    if f.wall_force_N is not None:
        bead = p.tr.data["body_id"][nodes.start]
        reaction = f.wall_force_N[bead, 1]
        if np.isfinite(reaction):
            load = reaction
    # A transient encounter with the bed is distinct from continuous residence.
    on_bed = clearance <= p.case["physics"]["dhat"]
    if on_bed:
        p.summary.setdefault("first_floor_s", f.t_s)
    history = p.state.setdefault("tail", [])
    history.append((f.t_s, center[1], on_bed, pos[:, 1].max(), bottom))
    while len(history) > 1 and history[1][0] <= f.t_s-.02+1e-14:
        history.pop(0)
    swing = np.ptp([v[1] for v in history])
    stable = f.t_s >= .02-1e-14 and swing < .5*p.dx
    floating = stable and all(not bed and low < opt["surface_y_m"] < high
                              for _, _, bed, high, low in history)
    return dict(bead_com_y_m=center[1], bead_bottom_m=bottom, immersion_m=opt["surface_y_m"]-bottom,
                floor_gap_m=clearance, meniscus_depression_m=depression, water_lift_N=load,
                com_range_20ms_m=swing, settled_on_bed=int(stable and all(v[2] for v in history)),
                settled_floating=int(floating))
