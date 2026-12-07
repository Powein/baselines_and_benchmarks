"""Sponge and float measurements at real accepted endpoints (SI)."""
import numpy as np
from scipy.spatial import ConvexHull, cKDTree
from trimesh.triangles import closest_point

from .probes import components


def outer_sample_ids(tr, stride, interval_s=None):
    """Select stored outer configurations for an audit, also for a changing physical time step."""
    if interval_s is None:
        return sorted(set(range(0, len(tr.outer), stride)) | {len(tr.outer)-1})
    if not np.isfinite(interval_s) or interval_s <= 0.:
        raise ValueError("The physical sample interval must be positive")
    t = tr.t[tr.outer]
    samples = np.arange(t[0], t[-1]+1e-12, interval_s)
    selected = [int(np.argmin(np.abs(t-time))) for time in samples]
    if not np.allclose(t[selected], samples, rtol=0., atol=1e-12):
        raise ValueError("A requested physical sample time is missing from the stored outer clock")
    return sorted(set(selected) | {len(t)-1})


def _nodes(p, name):
    group = next(g for g in p.case["groups"] if g["name"] == name)
    return slice(group["start"], group["start"] + group["count"])


def _duck_motion(p, f, opt):
    nodes = _nodes(p, opt["duck"])
    x, ref = f.x[nodes], p.tr.data["x_ref"][nodes]
    mass = p.tr.data["mass"][nodes]
    com, start = (np.average(a, weights=mass, axis=0) for a in (x, ref))
    lift = com[1] - start[1]
    gap = x[:, 1].min() - opt["floor_y_m"]
    # The least-squares rigid rotation separates pitch from translation or compression.
    u, _, vt = np.linalg.svd(((ref-start)*mass[:, None]).T @ (x-com))
    u[:, -1] *= np.linalg.det(u @ vt)
    rotation = u @ vt
    up = rotation[1]
    tilt = np.degrees(np.arccos(np.clip(up[1], -1., 1.)))
    fluid_force_y = None
    if f.wall_force_N is not None:
        gid = p.tr.data["body_id"][nodes.start]
        force = f.wall_force_N[gid, 1]
        if np.isfinite(force):
            fluid_force_y = force
    motion = dict(duck_com_lift_m=lift, duck_bottom_gap_m=gap, duck_tilt_deg=tilt, duck_fluid_force_y_N=fluid_force_y,
                  duck_com_vy_m_s=np.average(f.v[nodes, 1], weights=mass) if f.v is not None else None)
    residual = (x-com) - (ref-start) @ rotation
    return motion, np.sqrt(np.average((residual**2).sum(axis=1), weights=mass))


def duck_motion(p, f, opt):
    motion, _ = _duck_motion(p, f, opt)
    for key in ("duck_com_lift_m", "duck_bottom_gap_m"):
        p.peak("peak_"+key, motion[key])
    return motion


def _rain_pore_drainage(p, f, ids, pore, below, well):
    stages = p.case.get("stages", [])
    if not stages or stages[0]["name"] != "rain":
        return {}
    if np.isclose(f.t_s, stages[0]["duration_s"], rtol=0., atol=1e-12):
        tagged = np.zeros(len(f.active_fluid), dtype=bool)
        tagged[ids[pore]] = True
        p.state["rain_pore"] = tagged
        p.state["crossed_rack"] = np.zeros_like(tagged)
    if "rain_pore" not in p.state:
        return dict(rain_pore_drained_kg=None, rain_pore_in_well_kg=None)
    # Follow the same material IDs. A particle that returns above the rack
    # and falls again contributes only once to the cumulative drainage.
    tagged = p.state["rain_pore"][ids]
    crossed = p.state["crossed_rack"]
    crossed[ids[tagged & below]] = True
    mass = p.tr.data["mass"]
    drained = mass[np.flatnonzero(crossed)].sum()
    p.peak("peak_rain_pore_drained_kg", drained)
    return dict(rain_pore_drained_kg=drained, rain_pore_in_well_kg=mass[ids[tagged & well]].sum())


def _foam_material(p, f, nodes, radius):
    if "foam_material" not in p.state:
        ref = p.tr.data["x_ref"][nodes]
        xz = ref[:, (0, 2)]
        center = .5*(xz.min(axis=0)+xz.max(axis=0))
        core = np.linalg.norm(xz-center, axis=1) <= radius
        y = ref[:, 1]
        layers = [core & (y <= y.min()+.22*np.ptp(y)), core & (y >= y.max()-.22*np.ptp(y))]
        # Follow the same material points in the upper and lower layers throughout the press.
        weight = p.tr.data["mass"][nodes]
        axis_weights = np.zeros(len(y))
        for sign, layer in zip((-1., 1.), layers):
            if not layer.any():
                raise ValueError("The sponge core must contain both reference material layers")
            axis_weights[layer] = sign*weight[layer]/weight[layer].sum()
        cells = p.tr.data["tet"]
        cells = cells[p.tr.data["body_id"][cells[:,0]] == p.tr.data["body_id"][nodes.start]]-nodes.start
        edges = ref[cells[:,1:]]-ref[cells[:,:1]]
        volume = np.abs(np.linalg.det(edges))/6.
        p.state["foam_material"] = (axis_weights, axis_weights@y, cells, np.linalg.inv(edges), volume/volume.sum())
    weights, initial, cells, inverse, volume_weight = p.state["foam_material"]
    x = f.x[nodes]
    separation = weights@x[:, 1]
    min_sep = p.state["min_core_span"] = min(p.state.get("min_core_span", initial), separation)
    loss = initial-min_sep
    # Row-wise edge matrices give F-transpose. The Green strain is invariant under rigid rotations.
    ft = inverse@(x[cells[:,1:]]-x[cells[:,:1]])
    strain = .5*(ft@ft.transpose(0,2,1)-np.eye(3))
    return dict(sponge_core_layer_separation_m=separation, sponge_core_compression=1.-separation/initial,
                sponge_core_recovered_fraction=(separation-min_sep)/loss if loss > .01*initial else None,
                sponge_green_strain_rms=np.sqrt(np.sum(volume_weight*np.sum(strain**2, axis=(1,2)))))


def sponge_squeeze(p, f, opt):
    nodes = _nodes(p, opt["sponge"])
    foam = f.x[nodes]
    height = np.ptp(foam[:, 1])
    compression = 1. - height/np.ptp(p.tr.data["x_ref"][nodes, 1])
    ids = np.flatnonzero(f.active_fluid)
    x, mass = f.x[ids], p.tr.data["mass"][ids]
    # The exterior convex envelope is recomputed after deformation. Inset by half
    # a particle to exclude the outside wetting film; particles stay outside FEM cells.
    candidate = ((x > foam.min(axis=0)) & (x < foam.max(axis=0))).all(axis=1)
    pore = candidate.copy()
    if candidate.any():
        planes = ConvexHull(foam).equations
        positions = x[candidate]
        inside = np.ones(len(positions), dtype=bool)
        for plane in planes:
            inside &= positions @ plane[:3] + plane[3] < -.5*p.dx
        pore[candidate] = inside
    pore_mass = mass[pore].sum()
    below = x[:, 1] < opt["rack_bottom_y_m"]
    if "well_radius_m" in opt:
        footprint = np.hypot(x[:, 0], x[:, 2]) <= opt["well_radius_m"]
    else:
        footprint = (np.abs(x[:, (0, 2)]) <= opt["well_half_xz_m"]).all(axis=1)
    well = footprint & (x[:, 1] <= opt["well_lip_y_m"]) & (x[:, 1] >= opt.get("well_floor_y_m", 0.))
    p.peak("peak_sponge_compression", compression)
    p.peak("peak_pore_water_kg", pore_mass)
    values = dict(pore_water_kg=pore_mass, below_rack_water_kg=mass[below].sum(),
                  well_water_kg=mass[well].sum(), sponge_compression=compression,
                  sponge_height_m=height, sponge_below_rail_top_m=max(0., opt["rack_top_y_m"]-foam[:, 1].min()))
    if "chamber_half_width_m" in opt:
        values.update(_foam_material(p, f, nodes, opt.get("core_radius_m", .020)))
        half = opt["chamber_half_width_m"]
        outside = ((np.abs(x[:, (0,2)]) > half+1e-12).any(axis=1) |
                   (x[:, 1] > opt["roof_y_m"]+1e-12) | (x[:, 1] < -1e-12) |
                   (~footprint & (x[:, 1] < opt["well_lip_y_m"]-1e-12)))
        values["outside_chamber_water_kg"] = mass[outside].sum()
        p.peak("peak_outside_chamber_water_kg", values["outside_chamber_water_kg"])
        y_ref = p.tr.data["x_ref"][nodes, 1]
        h0 = np.ptp(y_ref)
        crest = opt["rack_top_y_m"]
        above0 = y_ref.max()-crest
        above = max(0., foam[:, 1].max()-crest)
        values["sponge_above_screen_m"] = above
        values["sponge_above_screen_compression"] = 1.-above/above0
        min_above = p.state["min_above_m"] = min(p.state.get("min_above_m", above0), above)
        loss = above0-min_above
        values["sponge_above_screen_recovered_fraction"] = (above-min_above)/loss if loss > .01*above0 else None
        p.peak("peak_sponge_above_screen_compression", values["sponge_above_screen_compression"])
        minimum = p.state["min_height_m"] = min(p.state.get("min_height_m", h0), height)
        values["sponge_recovered_fraction"] = (height-minimum)/(h0-minimum) if h0-minimum > .01*h0 else None
    values.update(_rain_pore_drainage(p, f, ids, pore, below, well))
    if "platen" in opt:
        slab = _nodes(p, opt["platen"])
        ref_y = p.tr.data["x_ref"][slab, 1]
        shift = f.x[slab, 1] - ref_y
        error = np.abs(shift[ref_y == ref_y.min()] - shift[ref_y == ref_y.max()].mean()).max()
        values["platen_face_error_m"] = error
        p.peak("peak_platen_face_error_m", error)
    return values


def _triangle_index(triangles, dx):
    # Work in particle spacings for the closest-point predicates on small facets.
    tri = triangles/dx
    centers = tri.mean(axis=1)
    radius = np.linalg.norm(tri-centers[:, None], axis=2).max()
    return tri, cKDTree(centers), radius


def _near_surface(x, dx, index):
    tri, tree, radius = index
    near = np.zeros(len(x), bool)
    ids = np.flatnonzero(((x >= (tree.mins-radius-1.25)*dx) &
                          (x <= (tree.maxes+radius+1.25)*dx)).all(axis=1))
    for chunk in np.array_split(ids, max(1, (len(ids)+511)//512)):
        if not len(chunk):
            continue
        q = x[chunk]/dx
        candidates = tree.query_ball_point(q, radius+1.25)
        count = np.fromiter(map(len, candidates), int, len(q))
        if not count.any():
            continue
        a = np.repeat(np.arange(len(q)), count)
        b = np.concatenate([part for part in candidates if part]).astype(int)
        distance = np.linalg.norm(q[a]-closest_point(tri[b], q[a]), axis=1)
        near[chunk[a[distance <= 1.25]]] = True
    return near


def _resident(p, f, key, ids, seconds):
    if key not in p.state:
        p.state[key] = np.full(len(f.active_fluid), np.nan)
    since = p.state[key]
    present = np.zeros(len(since), bool)
    present[ids] = True
    since[~present] = np.nan
    since[present & np.isnan(since)] = f.t_s
    return p.tr.data["mass"][ids[f.t_s-since[ids] >= seconds-1e-12]].sum()


def wet_ducks(p, f, opt):
    x, mass = p.fluid(f)
    ids = np.flatnonzero(f.active_fluid)
    values = {}
    for name in opt["ducks"]:
        motion, rms = _duck_motion(p, f, dict(duck=name, floor_y_m=opt["floor_y_m"]))
        values.update({name+k[4:]: v for k, v in motion.items()})
        if name not in p.state:
            faces = p.faces(name)
            ref = p.tr.data["x_ref"][faces]
            normal = np.cross(ref[:, 1]-ref[:, 0], ref[:, 2]-ref[:, 0])
            y = ref[:, :, 1]
            # Identify material on the head and upper back in the dry rest pose.
            upper = (y.mean(axis=1) > y.min()+.46*np.ptp(y)) & (normal[:, 1] > 0.)
            p.state[name] = faces[upper]
        near = _near_surface(x, p.dx, _triangle_index(f.x[p.state[name]], p.dx))
        values[name+"_upper_skin_water_kg"] = mass[near].sum()
        exposed = near & (x[:, 1] > opt["well_lip_y_m"])
        values[name+"_upper_skin_water_above_lip_kg"] = mass[exposed].sum()
        values[name+"_resident_above_lip_kg"] = _resident(p, f, name+"_since", ids[exposed],
                                                          opt.get("residence_s", .004))
        values[name+"_nonrigid_rms_m"] = rms
        for field in ("_com_lift_m", "_bottom_gap_m", "_upper_skin_water_kg", "_resident_above_lip_kg", "_nonrigid_rms_m"):
            p.peak("peak_"+name+field, values[name+field])
    return values


def _falling_drops(x, mass, dx, opt):
    # A halo wider than the connectivity radius ensures that a counted cluster
    # cannot connect to water outside the measured slab. Exclude wall-bound spray.
    low, high = opt.get("fall_floor_y_m", .022), opt["rack_bottom_y_m"]-1.5*dx
    mask = (x[:, 1] >= low-2*dx) & (x[:, 1] <= high+2*dx)
    points = x[mask]
    result = dict(detached_fall_clusters=0, detached_fall_water_kg=0., largest_detached_fall_kg=0.)
    if len(points):
        n, labels = components(points, dx)
        count = np.bincount(labels, minlength=n)
        amounts = np.bincount(labels, weights=mass[mask], minlength=n)
        excluded = ((points[:, 1] < low) | (points[:, 1] > high) |
                    (np.abs(points[:, (0,2)]).max(axis=1) > opt.get("wall_half_width_m", .046)-2*dx))
        keep = count >= 6
        keep[labels[excluded]] = False
        result.update(detached_fall_clusters=int(keep.sum()), detached_fall_water_kg=amounts[keep].sum(),
                      largest_detached_fall_kg=amounts[keep].max(initial=0.))
    return result


def screen_drainage(p, f, opt):
    ids = np.flatnonzero(f.active_fluid)
    x, mass = f.x[ids], p.tr.data["mass"][ids]
    if "underside" not in p.state:
        tri = p.tr.data["x_ref"][p.faces(opt["screen"])]
        normals = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])
        p.state["underside"] = _triangle_index(tri[normals[:, 1] < 0.], p.dx)
        p.state["passed"] = np.zeros(len(f.active_fluid), bool)
        p.state["was_resident"] = np.zeros_like(p.state["passed"])
        p.state["released"] = np.zeros_like(p.state["passed"])
    below = x[:, 1] <= opt["rack_bottom_y_m"]
    near = _near_surface(x[below], p.dx, p.state["underside"])
    attached = ids[below][near]
    seconds = opt.get("residence_s", .004)
    resident = _resident(p, f, "since", attached, seconds)
    p.state["was_resident"][attached[f.t_s-p.state["since"][attached] >= seconds-1e-12]] = True
    y = f.x[:len(f.active_fluid), 1]
    if "previous_y" in p.state:
        cross = (p.state["previous_y"][ids] >= opt["crossing_y_m"]) & (y[ids] < opt["crossing_y_m"])
        crossed = ids[cross]
        p.state["passed"][crossed] = True
        p.state["released"][crossed[p.state["was_resident"][crossed]]] = True
    p.state["previous_y"] = np.copy(y)
    return dict(**_falling_drops(x, mass, p.dx, opt), screen_underside_water_kg=mass[below][near].sum(),
                screen_underside_resident_kg=resident, below_screen_water_kg=mass[below].sum(),
                screen_resident_then_midplane_kg=p.tr.data["mass"][:len(y)][p.state["released"]].sum(),
                first_midplane_drainage_kg=p.tr.data["mass"][:len(y)][p.state["passed"]].sum())
