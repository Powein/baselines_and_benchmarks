"""Measurements on accepted material configurations, in SI units."""
import numpy as np
from scipy.spatial import cKDTree
from trimesh.triangles import closest_point

from .probes import components


def _body(p, name):
    if name not in p.state:
        g = next(g for g in p.case["groups"] if g["name"] == name)
        nodes = slice(g["start"], g["start"] + g["count"])
        p.state[name] = (nodes, p.faces(name), p.tr.data["x_ref"][nodes])
    return p.state[name]


def _skin_faces(points, tree, triangles, reach):
    """Nearest material face within reach, including contacts near an edge or vertex."""
    nearest = np.full(len(points), -1, dtype=int)
    best = np.full(len(points), np.inf)
    if not len(points):
        return nearest
    for start in range(0, len(triangles), 256):
        tri = triangles[start:start+256]
        centers = tri.mean(axis=1)
        radii = np.linalg.norm(tri-centers[:, None], axis=2).max(axis=1)
        hits = tree.query_ball_point(centers, radii+reach)
        sizes = np.fromiter(map(len, hits), dtype=int, count=len(hits))
        if not sizes.any():
            continue
        faces = np.repeat(np.arange(len(tri)), sizes)
        ids = np.concatenate(hits).astype(int)
        # Closest-point tolerances in trimesh are absolute. Use particle-scale coordinates
        # so that a 20 µm triangle does not get classified as a line segment.
        scaled = (tri[faces] - points[ids, None])/reach
        delta = closest_point(scaled, np.zeros((len(ids),3))) * reach
        distances = np.einsum("ij,ij->i", delta, delta)
        keep = (distances <= reach**2) & (distances < best[ids])
        ids, faces, distances = ids[keep], faces[keep], distances[keep]
        np.minimum.at(best, ids, distances)
        wins = distances == best[ids]
        nearest[ids[wins]] = start + faces[wins]
    return nearest


def _wet_area(tree, triangles, dx):
    sites = (triangles + triangles.mean(axis=1)[:, None]) / 2
    wet = tree.query(sites.reshape(-1,3), distance_upper_bound=dx)[0] < dx
    areas = np.linalg.norm(np.cross(triangles[:,1]-triangles[:,0], triangles[:,2]-triangles[:,0]), axis=1)
    return float(np.average(wet.reshape(-1,3).mean(axis=1), weights=areas))


def _arm_surface(p, f, name):
    nodes, tri, ref = _body(p, name)
    shift = f.x[nodes] - ref
    # The fixed-node set follows the grip in the driven case, including across stage boundaries.
    displacement = shift - shift[p.tr.data["fixed"][nodes].astype(bool)].mean(axis=0)
    x, mass = p.fluid(f)
    tree = cKDTree(x)
    skin = f.x[tri]
    nearest = _skin_faces(x, tree, skin, 1.25*p.dx)
    wet = _wet_area(tree, skin, p.dx) if len(x) else 0.
    return x, mass, nearest, wet, ref, displacement


def armadillo_jet(p, f, opt):
    x, mass, face, wet, ref, shift = _arm_surface(p, f, opt["body"])
    ears = (ref[:,1] > .0185) & (np.abs(ref[:,0]) < .0035)
    torso = (ref[:,1] > .009) & (ref[:,1] < .014) & (np.abs(ref[:,0]) < .003)
    def deflection(region):
        return np.linalg.norm(shift[region], axis=1).max()
    # With a single target and a closed liquid inventory, its total fluid impulse follows from ΔP.
    impulse, drag = None, None
    if f.v is not None:
        momentum = np.dot(mass, f.v[:p.tr.nf][f.active_fluid] @ opt["axis"])
        weight = mass.sum()*p.case["physics"]["gravity"]*opt["axis"][1]
        initial = p.state.setdefault("initial_momentum", momentum)
        impulse = initial + weight*f.t_s - momentum
        if p.index:
            last_t, last_p = p.state["previous_momentum"]
            drag = weight - (momentum-last_p)/(f.t_s-last_t)
        p.state["previous_momentum"] = (f.t_s, momentum)
    ear, trunk = deflection(ears), deflection(torso)
    p.peak("peak_ear_deflection_m", ear)
    p.peak("peak_torso_deflection_m", trunk)
    p.peak("peak_jet_drag_N", drag)
    return dict(ear_deflection_m=ear, torso_deflection_m=trunk, wet_area_fraction=wet,
                attached_mass_kg=mass[face >= 0].sum(), axial_fluid_impulse_Ns=impulse, axial_jet_drag_N=drag)


def _bridge_episode(p, t, spans):
    """Time bounds refer to observed endpoints. An open final episode is right-censored."""
    if spans is None:
        # Re-immersion hides the free bridge. Losing sight of it is not a breakup.
        p.state.pop("bridge_start", None)
    elif spans:
        start = p.state.setdefault("bridge_start", t)
        p.peak("longest_observed_bridge_s", t-start)
    elif "bridge_start" in p.state:
        p.state.pop("bridge_start")
        p.state["last_break"] = t
    return p.state.get("last_break")


def armadillo_lift(p, f, opt):
    x, mass, face, wet, ref, shift = _arm_surface(p, f, opt["body"])
    _, tri, _ = _body(p, opt["body"])
    tip = np.abs(ref[:,0]) >= .006
    sag = (-shift[tip,1]).max()
    near = face >= 0
    level = opt["level_y_m"]
    above = x[:,1] > level+p.dx
    # Label only elevated liquid for the inventory: a splash elsewhere in the bath cannot count.
    _, lifted = components(x[above], p.dx)
    carried = np.isin(lifted, lifted[near[above]])
    elevated = mass[above][carried].sum()
    near_high = near & above
    # Lateral hands/fingers vs central armour, by the nearest face in the reference pose.
    face_x = p.tr.data["x_ref"][tri[face[near_high]],0].mean(axis=1)
    tip_mass = mass[near_high][np.abs(face_x) >= .006].sum()
    gap = f.x[tri,1].min()-level
    emerged = gap > p.dx
    spans = False
    residual = 0. if emerged else None
    drop_masses = np.empty(0)
    if near.any():
        _, labels = components(x, p.dx)
        inventory = np.bincount(labels, weights=mass)
        # A drop can hang from an exposed finger while a different finger is still submerged.
        drops = np.setdiff1d(labels[near_high], labels[x[:,1] <= level])
        drop_masses = inventory[drops]
        if emerged:
            attached = np.unique(labels[near])
            deep = x[:,1] < level-p.dx
            if deep.any():
                bath = np.bincount(labels[deep], weights=mass[deep]).argmax()
                spans = bool(np.any(attached == bath))
            residual = None if spans else inventory[attached].sum()
    breakup = _bridge_episode(p, f.t_s, spans if emerged else None)
    entrained = elevated if emerged else None
    p.peak("peak_carried_mass_kg", entrained)
    p.peak("peak_tip_sag_m", sag)
    return dict(elevated_connected_mass_kg=elevated, entrained_mass_kg=entrained, residual_mass_kg=residual,
                isolated_drop_mass_kg=drop_masses.sum(), isolated_drop_count=len(drop_masses),
                largest_drop_mass_kg=drop_masses.max(initial=0.),
                fully_emerged=int(emerged), near_tip_mass_kg=tip_mass,
                near_armour_mass_kg=mass[near_high].sum()-tip_mass, tip_sag_m=sag, wet_area_fraction=wet,
                clearance_above_bath_m=gap, bath_bridge=int(spans) if emerged else None, observed_break_time_s=breakup)


def _ball_release(p, t, spans, gap, relative, impact_speed):
    """Bracket the last bridge and retain restitution only in a free opening episode."""
    breakup = _bridge_episode(p, t, spans)
    if spans:
        p.state["last_spanning_s"] = t
        p.state.pop("last_break", None)
        breakup = None
    p.summary["break_last_connected_s"] = p.state["last_spanning_s"] if breakup is not None else None
    p.summary["break_first_separated_s"] = breakup
    if spans or gap <= p.dx:
        p.state["encountered"] = True
        # A transient gap followed by renewed contact cannot certify free separation.
        p.state.pop("restitution", None)
        p.state.pop("released_s", None)
    elif (p.state.get("encountered") and relative is not None and relative > 0
          and (not p.tr.nf or breakup is not None)):
        p.state.setdefault("restitution", relative/impact_speed)
        p.state.setdefault("released_s", t)
    release = p.state.get("released_s")
    return dict(observed_break_time_s=breakup, free_restitution=p.state.get("restitution"),
                free_release_s=release, free_duration_s=t-release if release is not None else None)


def ball_collision(p, f, opt):
    x, mass = p.fluid(f)
    tree = cKDTree(x)
    centers, speeds, extents, near = [], [], [], []
    ratios = []
    for name in opt["bodies"]:
        nodes, tri, ref = _body(p, name)
        pos, weights = f.x[nodes], p.tr.data["mass"][nodes]
        centers.append(np.average(pos, weights=weights, axis=0))
        if f.v is not None:
            speeds.append(np.average(f.v[nodes,0], weights=weights))
        extents.append([pos[:,0].min(), pos[:,0].max()])
        ratios.append(np.ptp(pos[:,0])/np.ptp(ref[:,0]))
        near.append(_skin_faces(x, tree, f.x[tri], 1.25*p.dx) >= 0)
    compression = max(0., 1.-np.mean(ratios))
    separation = centers[1][0]-centers[0][0]
    gap = extents[1][0]-extents[0][1]
    slab = (x[:,0] >= extents[0][1]-.5*p.dx) & (x[:,0] <= extents[1][0]+.5*p.dx)
    midpoint = np.mean(centers,axis=0)
    radius = np.ptp(ref[:,0])/2
    slab &= np.linalg.norm(x[:,1:]-midpoint[1:], axis=1) <= radius
    bridge_mass = 0.
    spans = False
    if all(a.any() for a in near):
        _, labels = components(x, p.dx)
        shared = np.intersect1d(labels[near[0]], labels[near[1]])
        spans = bool(len(shared))
        bridge_mass = mass[slab & np.isin(labels, shared)].sum()
    relative = (speeds[1]-speeds[0]) if speeds else None
    release = _ball_release(p, f.t_s, spans, gap, relative, opt["impact_speed_m_s"])
    p.peak("peak_axial_compression", compression)
    previous = p.summary.get("min_center_distance_m", separation)
    p.summary["min_center_distance_m"] = min(previous, separation)
    return dict(axial_compression=compression, center_distance_m=separation, axial_skin_gap_m=gap,
                relative_velocity_m_s=relative, bridge_mass_kg=bridge_mass, film_bridge=int(spans),
                **release)
