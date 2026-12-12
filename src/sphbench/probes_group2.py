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
    p.summary.setdefault("peak_crown_height_s", None)
    if height > p.summary.get("peak_crown_height_m", 0.):
        p.summary["peak_crown_height_s"] = getattr(f, "t_s", None)
    p.peak("peak_crown_height_m", height)
    p.peak("peak_crown_radius_m", radius)
    # Count multi-particle ejecta separately. An isolated point is not a resolved droplet.
    sizes = np.bincount(labels[satellites], minlength=count)
    groups = int(np.count_nonzero(sizes >= 2))
    p.peak("peak_detached_pool_groups", groups)
    return dict(crown_height_m=height, crown_radius_m=radius, escaped_particle_fraction=escaped.mean(),
                crown_fall_from_peak_m=p.summary["peak_crown_height_m"]-height,
                detached_pool_splash_particles=int(satellites.sum()),
                detached_pool_splash_components=int(np.count_nonzero(sizes)),
                detached_pool_groups=groups,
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


def sphere_tail(p, f, opt):
    points, _ = p.fluid(f)
    radius = opt["radius_m"]
    central = np.hypot(points[:, 0], points[:, 2]) <= .45*radius
    # Require centreline liquid in every axial band from the pole to 0.6 R below it.
    depth = -points[central, 1] - radius
    bands = max(2, int(np.ceil(.6*radius/(2*p.dx))))
    counts, _ = np.histogram(depth, bins=bands, range=(0., .6*radius))
    radii = np.linalg.norm(points, axis=1)
    near = (np.abs(radii-radius) <= 2*p.dx) & (radii > 0)
    skin = points[near]
    polar = np.degrees(np.arccos(np.clip(skin[:, 1]/radii[near], -1, 1)))
    fractions = []
    for angle in (15, 45, 75, 105, 135):
        ring = skin[(polar >= angle) & (polar < angle+30)]
        fractions.append(_angular_coverage(ring[:, 0], ring[:, 2], bins=16))
    return dict(central_tail_band_fraction=float(np.mean(counts >= 2)),
                min_shell_azimuth_fraction=min(fractions), lower_shell_azimuth_fraction=fractions[-1])


def _event_span(p, key, t_s, present):
    """Report physical duration, independent of accepted-step bisections."""
    p.summary.setdefault(f"first_{key}_s", None)
    p.summary.setdefault(f"longest_{key}_s", None)
    if not present:
        p.state.pop(key, None)
        return
    if p.summary[f"first_{key}_s"] is None:
        p.summary[f"first_{key}_s"] = t_s
    start = p.state.setdefault(key, t_s)
    p.peak(f"longest_{key}_s", t_s-start)


def chain_sections(p, f, opt):
    row = _chain_sections(p, f, opt)
    _event_span(p, "orthogonal_leaf", f.t_s, row["orthogonal_x_leaf"])
    p.peak("max_chain_leaves", row["chain_leaves"])
    return row


def _chain_sections(p, f, opt):
    points, _ = p.fluid(f)
    depth = opt["collision_y_m"] - points[:, 1]
    row = dict(first_z_leaf=0, orthogonal_x_leaf=0, orthogonal_depth_m=None, chain_leaves=0)
    if not np.any(depth > 0):
        return row
    groups = p.tr.data["body_id"][:p.tr.nf][f.active_fluid][depth > 0]
    points, depth = points[depth > 0], depth[depth > 0]
    _, labels = components(points, p.dx)
    mixed = np.intersect1d(labels[groups == 0], labels[groups == 1])
    if not len(mixed):
        return row
    keep = labels == mixed[np.argmax(np.bincount(labels)[mixed])]
    points, depth = points[keep], depth[keep]
    bands = np.floor(depth/(3*p.dx)).astype(int)
    last, expected = 0, 1
    for band in range(1 + bands.max()):
        section = points[bands == band]
        axis = 0
        if len(section) >= 12:
            wx, wz = np.ptp(np.percentile(section[:, [0, 2]], [10, 90], axis=0), axis=0) + p.dx
            axis = 1 if wz >= 1.5*wx else (-1 if wx >= 1.5*wz else 0)
        # Count alternating runs, never two Z lobes separated only by round sections.
        if axis == last == expected:
            row["chain_leaves"] += 1
            row["first_z_leaf"] = 1
            if row["chain_leaves"] == 2:
                row.update(orthogonal_x_leaf=1, orthogonal_depth_m=band*3*p.dx)
            expected *= -1
        last = axis
    return row


def opposed_bell(p, f, opt):
    row = _opposed_bell(p, f, opt)
    _event_span(p, "bell_axis_fill", f.t_s, row["bell_axis_filled"])
    clearance = row["bell_bottom_clearance_m"]
    p.summary.setdefault("first_bell_near_bottom_s", None)
    if clearance is not None and clearance <= 2*p.dx and p.summary["first_bell_near_bottom_s"] is None:
        p.summary["first_bell_near_bottom_s"] = f.t_s
    return row


def _opposed_bell(p, f, opt):
    points, _ = p.fluid(f)
    r = np.hypot(points[:, 0], points[:, 2])
    a = opt["jet_radius_m"]
    depth = opt["impact_y_m"] - points[:, 1]
    row = dict(annulus_radius_m=None, lower_annulus_radius_m=None, annulus_return_fraction=None,
               lower_annulus_depth_m=None, bell_bottom_clearance_m=None, bell_axis_filled=0,
               bell_axis_fill_y_m=None, bell_throat_radius_m=None, bell_throat_y_m=None)
    if not len(r):
        return row
    bottom = p.case["outflows"][0]["min"][1]
    row["bell_bottom_clearance_m"] = points[:, 1].min()-bottom
    _, labels = components(points, p.dx)
    impact = (r < 1.2*a) & (np.abs(depth) < a)
    if not impact.any():
        return row
    connected = labels == np.bincount(labels[impact]).argmax()
    # Keep the free annulus outside both supply jets; reject jets and isolated spray.
    bins = np.floor(depth / p.dx).astype(int)
    rings = []
    for band in np.unique(bins[connected]):
        keep = connected & (bins == band) & (r > 1.2*a)
        if _angular_coverage(points[keep, 0], points[keep, 2]) >= .75:
            rings.append((band, float(np.median(r[keep]))))
    if rings:
        widest, radius = max(rings, key=lambda ring: ring[1])
        row["annulus_radius_m"] = radius
        lower, lower_radius = rings[-1]
        if lower > max(widest, 0):
            row.update(lower_annulus_radius_m=lower_radius, annulus_return_fraction=1-lower_radius/radius,
                       lower_annulus_depth_m=(lower+.5)*p.dx)
        # The historic ring probe excludes r < 1.2a, exactly where a return can
        # form a full jet. Measure the free component below the lower nozzle back.
        sources = p.tr.data["body_id"][:p.tr.nf][f.active_fluid]
        if len(np.unique(sources[connected])) == 2:
            nozzle_floor = p.tr.data["x_ref"][p.tr.nf:, 1].min()
            top = min(nozzle_floor-p.dx, opt["impact_y_m"]-(widest+1)*p.dx)
            free = connected & (points[:, 1] < top) & (points[:, 1] > bottom+2*p.dx)
            _bell_throat(row, points[free], top, radius, p.dx)
    return row


def _bell_throat(row, points, top, widest_radius, dx):
    """Detect a resolved core in consecutive free sections, not a single axial particle."""
    bands = np.floor((top-points[:, 1])/(2*dx)).astype(int)
    grid = np.arange(-2., 2.1, .5)
    disk = np.column_stack([v.ravel() for v in np.meshgrid(grid, grid)])
    disk = dx*disk[np.linalg.norm(disk, axis=1) <= 2.]
    previous = None
    for band in np.unique(bands):
        xz = points[bands == band][:, [0, 2]]
        if len(xz) < 12 or _angular_coverage(*xz.T, bins=12) < .75:
            continue
        radius = np.linalg.norm(xz, axis=1)
        median = np.median(radius)
        if row["bell_throat_radius_m"] is None or median < row["bell_throat_radius_m"]:
            row.update(bell_throat_radius_m=median, bell_throat_y_m=top-(2*band+1)*dx)
        if (median <= .5*widest_radius and (radius <= dx).sum() >= 3
                and cKDTree(xz).query(disk)[0].max() <= 1.1*dx):
            if previous == band-1 and not row["bell_axis_filled"]:
                row.update(bell_axis_filled=1, bell_axis_fill_y_m=top-2*band*dx)
            previous = band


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
               sheet_axis_y_m=None, sheet_floor_clearance_m=None,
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
    # Near the axis a thin returning sheet cannot occupy 18 angular sectors.
    # Report its axial reach below the post separately from the qualified rings.
    axis = (r <= p.dx) & (y < -opt.get("post_height_m", .004)-p.dx)
    if axis.any():
        row["sheet_axis_y_m"] = y[axis].max()+opt["rim_y_m"]
    if p.case.get("outflows"):
        row["sheet_floor_clearance_m"] = y.min()+opt["rim_y_m"]-p.case["outflows"][0]["min"][1]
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
