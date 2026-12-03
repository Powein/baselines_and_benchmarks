import numpy as np
from scipy.spatial import cKDTree

from .probes import components


def nozzle_backflow(p, f, opt):
    """Count live centres upstream of a closed back, inside its projected footprint."""
    if "caps" not in p.state:
        caps = []
        for name, emitter in zip(opt["walls"], p.case["emitters"], strict=True):
            vertices = f.x[np.unique(p.faces(name))]
            origin, axis = np.asarray(emitter["origin"]), np.asarray(emitter["normal"])
            axis = axis / np.linalg.norm(axis)
            rel = vertices - origin
            axial = rel @ axis
            radius = np.linalg.norm(rel - axial[:, None]*axis, axis=1).max()
            caps.append((origin, axis, axial.min(), radius))
        p.state["caps"] = caps
    points, _ = p.fluid(f)
    behind = np.zeros(len(points), bool)
    for origin, axis, back, radius in p.state["caps"]:
        rel = points - origin
        axial = rel @ axis
        upstream = axial < back
        behind[upstream] |= np.linalg.norm(rel[upstream] - axial[upstream, None]*axis, axis=1) <= radius
    count = int(behind.sum())
    p.peak("max_particles_behind_nozzle_cap", count)
    return dict(particles_behind_nozzle_cap=count)


def crown(p, f, opt):
    x, mass = p.fluid(f)
    r = np.hypot(x[:, 0], x[:, 2])
    y = x[:, 1] - opt["level_y_m"]
    count, labels = components(x, p.dx)
    body = p.tr.data["body_id"][:p.tr.nf][f.active_fluid]
    pool = np.bincount(labels[body == 0], minlength=count).argmax()
    rim = (body == 0) & (labels == pool) & (r >= opt["drop_radius_m"]) & (y > .5*p.dx)
    height = y[rim].max()+.5*p.dx if rim.any() else 0.
    radius = r[rim].max()+.5*p.dx if rim.any() else 0.
    satellites = (body == 0) & (labels != pool) & (r >= opt["drop_radius_m"]) & (y > .5*p.dx)
    escaped = (r > opt["cup_radius_m"] if "cup_radius_m" in opt else
               np.max(np.abs(x[:, [0,2]]), axis=1) > opt["tank_half_m"])
    kinetic = .5*np.dot(mass, (f.v[:p.tr.nf][f.active_fluid]**2).sum(axis=1)) if f.v is not None else None
    initial = p.state.setdefault("initial_ke", kinetic)
    p.peak("peak_crown_height_m", height)
    p.peak("peak_crown_radius_m", radius)
    return dict(crown_height_m=height, crown_radius_m=radius, escaped_particle_fraction=escaped.mean(),
                detached_pool_splash_particles=int(satellites.sum()),
                detached_pool_splash_components=len(np.unique(labels[satellites])),
                liquid_kinetic_energy_J=kinetic, net_kinetic_loss_J=initial-kinetic if kinetic is not None else None)


def sphere(p, f, opt):
    x, mass = p.fluid(f)
    if "tri" not in p.state:
        p.state["tri"] = p.faces(opt["body"])
        p.state["body_id"] = next(g["id"] for g in p.case["groups"] if g["name"] == opt["body"])
    tri = f.x[p.state["tri"]]
    bary = (np.eye(3)*.5 + 1/6)
    sites = np.einsum("ij,fjk->fik", bary, tri).reshape(-1,3)
    area = np.repeat(np.linalg.norm(np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0]), axis=1)/6, 3)
    rel = sites-opt["center_m"]
    angle = np.degrees(np.arccos(np.clip(rel[:,1]/np.linalg.norm(rel, axis=1),-1,1)))
    wet = cKDTree(x).query(sites)[0] <= .95*p.dx
    def fraction(lo, hi):
        band = (angle >= lo) & (angle < hi)
        return np.average(wet[band], weights=area[band]) if band.any() else 0.
    sep = None
    for lo in range(0,180,10):
        if fraction(lo, lo+10) < .05:
            break
        sep = lo+10
    # Physical radial shell around the registered sphere; mark the finite-mesh coverage separately.
    gap = np.abs(np.linalg.norm(x-opt["center_m"], axis=1)-opt["radius_m"])
    load = f.wall_force_N[p.state["body_id"], 1] if f.wall_force_N is not None else np.nan
    p.peak("max_separation_angle_deg", sep)
    return dict(upper_wet_fraction=fraction(0,60), equator_wet_fraction=fraction(60,120),
                lower_wet_fraction=fraction(120,181), separation_angle_deg=sep, attached_mass_kg=mass[gap <= .95*p.dx].sum(),
                sphere_load_y_N=load if np.isfinite(load) else None)


def _angular_coverage(u, v, bins=24):
    sector = np.floor((np.arctan2(v,u)+np.pi)*bins/(2*np.pi)).astype(int) % bins
    return len(np.unique(sector))/bins


def sheet(p, f, opt):
    points, _ = p.fluid(f)
    downstream = points[:,1] < opt["collision_y_m"]-.5*p.dx
    x = points[downstream]
    row = dict(sheet_width_m=None, min_sheet_thickness_m=None, sheet_rms_thickness_m=None,
               sheet_outline_angular_fraction=None, largest_component_fraction=None, merged_downstream_fraction=None)
    if not len(x):
        return row
    _, labels = components(x, p.dx)
    counts = np.bincount(labels)
    row["largest_component_fraction"] = counts.max()/len(x)
    # Only a component fed by both nozzles qualifies as a merged sheet.
    groups = p.tr.data["body_id"][:p.tr.nf][f.active_fluid][downstream]
    mixed = np.intersect1d(labels[groups == 0], labels[groups == 1])
    if not len(mixed):
        row["merged_downstream_fraction"] = 0.
        return row
    largest_mixed = mixed[np.argmax(counts[mixed])]
    row["merged_downstream_fraction"] = counts[largest_mixed]/len(x)
    x = x[labels == largest_mixed]
    _, tile = np.unique(np.floor(x[:,1:]/(2*p.dx)).astype(int), axis=0, return_inverse=True)
    tile = tile.ravel()
    lo, hi = np.full(tile.max()+1,np.inf), np.full(tile.max()+1,-np.inf)
    np.minimum.at(lo,tile,x[:,0])
    np.maximum.at(hi,tile,x[:,0])
    width = np.ptp(x[:,2])+p.dx
    centered = x-x.mean(axis=0)
    row.update(sheet_width_m=width, min_sheet_thickness_m=(hi-lo).min()+p.dx,
               sheet_rms_thickness_m=np.sqrt(np.mean(centered[:,0]**2)),
               sheet_outline_angular_fraction=_angular_coverage(centered[:,1], centered[:,2]))
    p.peak("max_sheet_width_m", width)
    return row


def bell(p, f, opt):
    x, mass = p.fluid(f)
    r = np.hypot(x[:,0],x[:,2])
    y = x[:,1]-opt["rim_y_m"]
    # Keep the free sheet below the lip, including liquid returning alongside the thin stem.
    radius = opt["target_radius_m"]
    free = y < -opt.get("post_height_m", .004)
    if "stem_radius_m" in opt:
        free |= (y < -opt["rim_thickness_m"]-.5*p.dx) & (r > opt["stem_radius_m"]+p.dx)
    sheet = (y <= p.dx) & ((r >= radius) | free)
    row = dict(bell_radius_m=None, lower_ring_radius_m=None, lower_ring_y_m=None, closure_fraction=None,
               ring_azimuthal_fraction=None, ring_radial_rms_m=None, connected_sheet_fraction=None,
               widest_ring_radius_m=None, widest_ring_volume_thickness_m=None)
    if not sheet.any():
        return row
    _, labels = components(x, p.dx)
    angle = np.deg2rad(opt.get("cap_angle_deg", 0.))
    normal_gap = y*np.cos(angle) - (radius-r)*np.sin(angle)
    impact = (r < radius) & (abs(normal_gap) <= 1.5*p.dx)
    candidates = int(sheet.sum())
    sheet &= np.isin(labels, labels[impact])
    if not sheet.any():
        row["connected_sheet_fraction"] = 0.
        return row
    # Disconnected patches on the same cap must not fill one another's missing ring sectors.
    sheet &= labels == np.bincount(labels[sheet]).argmax()
    row["connected_sheet_fraction"] = sheet.sum()/candidates
    x, r, y, mass = x[sheet], r[sheet], y[sheet], mass[sheet]
    widest = r.max()
    row["bell_radius_m"] = widest
    p.peak("max_bell_radius_m", widest)
    # Compare like sections. A single off-axis satellite cannot define a closed ring.
    depth = np.floor(-y/p.dx).astype(int)
    rings = []
    for band in np.unique(depth):
        pick = depth == band
        coverage = _angular_coverage(x[pick,0], x[pick,2])
        if coverage >= .75:
            rings.append((band, np.median(r[pick]), coverage))
    if rings:
        waist, widest_ring, _ = max(rings, key=lambda ring: ring[1])
        row["widest_ring_radius_m"] = widest_ring
        # Volume per area of a full cylindrical band, using rest-volume mass/rho0.
        area = 2*np.pi*widest_ring*p.dx
        if area > 0:
            row["widest_ring_volume_thickness_m"] = mass[depth == waist].sum()/(p.case["physics"]["rho0"]*area)
    if len(rings) >= 2 and rings[-1][0] >= 1 and widest_ring > 0:
        band, lower, coverage = rings[-1]
        pick = depth == band
        row.update(lower_ring_radius_m=lower, lower_ring_y_m=y[pick].mean()+opt["rim_y_m"],
                   closure_fraction=1-lower/widest_ring, ring_azimuthal_fraction=coverage,
                   ring_radial_rms_m=np.sqrt(np.mean((r[pick]-lower)**2)))
    return row
