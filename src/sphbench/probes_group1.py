import csv

import numpy as np
import trimesh
from scipy.spatial import ConvexHull, QhullError

from .probes import components
from .drop_physics import central_stress, sessile_equilibrium
from .io import read_json


def sessile(p, f, opt):
    x, mass = p.fluid(f)
    y = x[:, 1] - opt["floor_y_m"]
    h = y.max() + p.dx/2
    center = np.average(x, axis=0, weights=mass)
    contact = x[y <= opt.get("contact_height_dx", .95)*p.dx]
    radius = np.linalg.norm((contact-center)[:, [0,2]], axis=1).max()+p.dx/2 if len(contact) else None
    theta = np.degrees(2*np.arctan2(h, radius)) if radius else None
    phy = p.case["physics"]
    if "equilibrium" not in p.state:
        target = phy["equilibrium_angles"][0] if read_json(p.run/"capabilities.json").get("prescribed_contact_angle", True) else None
        values = sessile_equilibrium(mass.sum()/phy["rho0"], phy["rho0"], phy["gravity"],
                                     phy["surface_tension"], target) if target is not None else (None, None, None)
        p.state["equilibrium"] = (target, *values)
    target, expected_h, expected_r, expected_angle = p.state["equilibrium"]
    p.peak("max_spread_radius_m", radius)
    return dict(drop_height_m=h, spread_radius_m=radius, apparent_angle_deg=theta, centroid_y_m=center[1],
                y_min_over_dx=y.min()/p.dx, young_angle_deg=target, ba_height_m=expected_h,
                ba_footprint_m=expected_r, ba_apparent_angle_deg=expected_angle,
                gravity_angle_correction_deg=expected_angle-target if expected_angle is not None else None,
                angle_error_deg=theta-expected_angle if theta is not None and expected_angle is not None else None)


def _level(x, dx, grid_lo):
    if not len(x):
        return None
    # One free-surface sample per vertical column, regardless of the water depth.
    _, ids = np.unique(np.floor((x[:, [0,2]]-grid_lo)/dx).astype(int), axis=0, return_inverse=True)
    ids = ids.ravel()
    tops = np.full(ids.max()+1, -np.inf)
    np.maximum.at(tops, ids, x[:, 1])
    return np.median(tops)+dx/2


def _column_turn(p, t, dh, theory):
    """Record the first resolved overshoot or undershoot, including its following retreat."""
    p.summary.setdefault("column_turn_s", None)
    p.summary.setdefault("column_turn_rise_m", None)
    p.summary.setdefault("column_retreat_m", None)
    if t is None or dh is None or not theory:
        return
    sign = np.sign(theory)
    if p.summary["column_turn_s"] is None:
        peak, when = p.state.setdefault("column_extreme", (dh, t))
        if sign*(dh-peak) > 0:
            p.state["column_extreme"] = dh, t
            return
        # A single bin change in the median meniscus can mimic a reversal.
        # Require motion by a full spacing and a return of at least half a spacing.
        if sign*peak < p.dx or sign*(peak-dh) < .5*p.dx:
            return
        p.summary.update(column_turn_s=when, column_turn_rise_m=peak)
    p.peak("column_retreat_m", sign*(p.summary["column_turn_rise_m"]-dh))


def capillary(p, f, opt):
    x, mass = p.fluid(f)
    r, radius = np.hypot(x[:, 0], x[:, 2]), opt["radius_m"]
    # The submerged end is open. Only consider columns above the tube entrance.
    inner = x[:, 1] >= opt.get("entrance_y_m", -.00125)
    if "grid_lo" not in p.state:
        p.state["grid_lo"] = np.asarray(opt.get("grid_lo", x[:,[0,2]].min(axis=0)-.5*p.dx))
    grid = p.state["grid_lo"]
    center = _level(x[inner & (r <= .5*radius)], p.dx, grid)
    wall = _level(x[inner & (r >= .55*radius) & (r < radius)], p.dx, grid)
    bore = inner & (r < radius)
    inside = _level(x[bore], p.dx, grid)
    outside = _level(x[r > radius+opt["wall_thickness_m"]+p.dx], p.dx, grid)
    dh = inside-outside if inside is not None and outside is not None else None
    physics = p.case["physics"]
    tube_mass = mass[bore].sum()
    initial_tube_mass = p.state.setdefault("initial_tube_mass_kg", tube_mass)
    volume_height = (tube_mass-initial_tube_mass)/(physics["rho0"]*np.pi*radius**2)
    cosine = np.cos(np.deg2rad(physics["equilibrium_angles"][opt["coating_id"]]))
    if abs(cosine) < 1e-12:
        cosine = 0.
    theory = 2*physics["surface_tension"]*cosine/(physics["rho0"]*abs(physics["gravity"])*radius)
    _column_turn(p, getattr(f, "t_s", None), dh, theory)
    if dh is not None:
        p.peak("peak_rise_m", dh)
        p.summary["minimum_rise_m"] = min(p.summary.get("minimum_rise_m", dh), dh)
    if outside is not None:
        p.peak("max_reservoir_excursion_m", abs(outside-p.state.setdefault("initial_reservoir_m", outside)))
    return dict(center_level_m=center, near_wall_level_m=wall, reservoir_level_m=outside, rise_m=dh,
                tube_liquid_mass_kg=tube_mass, tube_volume_height_change_m=volume_height,
                meniscus_wall_minus_center_m=wall-center if wall is not None and center is not None else None,
                radius_times_rise_m2=radius*dh if dh is not None else None, jurin_height_m=theory,
                jurin_ratio=dh/theory if dh is not None and abs(cosine)>1e-10 and theory else None)


def _hull(points):
    if len(points) >= 4:
        try:
            return ConvexHull(points)
        except QhullError:
            pass
    return None


def _axis_ratio(x):
    values = np.linalg.eigvalsh(np.cov(x.T))
    return np.sqrt(values[-1]/values[0]) if values[0] > 0 else None


def cube(p, f, opt):
    x, mass = p.fluid(f)
    hull = _hull(x)
    shape = (36*np.pi*hull.volume**2)**(1/3)/hull.area if hull is not None else None
    p.peak("max_sphericity", shape)
    geometry = dict(sphericity=shape, inertia_axis_ratio=_axis_ratio(x),
                    hull_area_m2=hull.area if hull is not None else None)
    # Even with rho=None, central_stress reconstructs the native density and forces.
    # External solvers may use a different EOS, kernel or surface-tension coefficient.
    if "native_pressure" not in p.state:
        p.state["native_pressure"] = (p.run is not None and
            read_json(p.run/"run_meta.json")["solver"] in ("sphipc_cpu", "sphipc_cuda"))
    if not p.state["native_pressure"]:
        return dict(**geometry, hull_surface_energy_J=None, core_minus_rim_pressure_Pa=None,
                    laplace_pressure_Pa=None, central_virial_pressure_Pa=None, virial_compression_Pa=None,
                    virial_surface_Pa=None, virial_repulsion_Pa=None, core_density_over_rho0=None,
                    shell_density_over_rho0=None, shell_to_core_density_ratio=None)
    phy = p.case["physics"]
    radius = (3*mass.sum()/(4*np.pi*phy["rho0"]))**(1/3)
    pressure = None
    if f.rho is not None and np.isfinite(f.rho[f.active_fluid]).all():
        density_ratio = f.rho[f.active_fluid]/phy["rho0"]
        e = np.maximum(density_ratio-1, 0.)
        # Thermodynamic pressure of the native smoothed one-sided compression potential.
        dp = np.where(e < .002, e**2/.004, e-.001)
        stress = phy["bulk_modulus"]*density_ratio**2*dp
        radial = np.linalg.norm(x-np.average(x, axis=0, weights=mass), axis=1)
        core, rim = np.quantile(radial, [.25,.75])
        pressure = stress[radial <= core].mean()-stress[radial >= rim].mean()
    return dict(**geometry,
                hull_surface_energy_J=phy["surface_tension"]*hull.area if hull is not None else None,
                core_minus_rim_pressure_Pa=pressure, laplace_pressure_Pa=2*phy["surface_tension"]/radius,
                **central_stress(x, mass, f.rho[f.active_fluid] if f.rho is not None else None, phy,
                                 repulsion_cutoff_ratio=opt.get("repulsion_cutoff_ratio")))


def coalescence(p, f, opt):
    x, mass = p.fluid(f)
    count, labels = components(x, p.dx)
    body = p.tr.data["body_id"][:p.tr.nf][f.active_fluid]
    common = np.intersect1d(labels[body == body[0]], labels[body != body[0]])
    neck = np.isin(labels, common) & (np.abs(x[:, 0]-opt["neck_x_m"]) <= p.dx/2)
    midplane = np.sqrt(mass[neck].sum()/(p.case["physics"]["rho0"]*p.dx*np.pi))
    # The disconnected pieces of a fragmented sheet do not define a single liquid neck.
    radius = midplane if count == 1 or not len(common) else None
    first = "first_single_component_s"
    p.summary.setdefault(first, None)
    if count == 1 and p.summary[first] is None:
        p.summary[first] = f.t_s
    hulls = [_hull(x[labels == j]) for j in range(count)]
    energy = sum(h.area for h in hulls if h is not None)*p.case["physics"]["surface_tension"]
    initial = p.state.setdefault("initial_hull_energy", energy)
    p.peak("max_neck_radius_m", radius)
    return dict(neck_radius_m=radius, mixed_midplane_equivalent_radius_m=midplane, components=count,
                largest_component_mass_fraction=np.bincount(labels,weights=mass).max()/mass.sum(),
                axis_ratio=_axis_ratio(x), hull_energy_drop_J=initial-energy)


OWNERS = ("free", "lower", "upper", "bridge", "rim", "lower_rim", "upper_rim", "bridge_rim")


def coating_swap(p, f, opt):
    x, mass = p.fluid(f)
    count, labels = components(x, p.dx)
    flags = np.zeros(len(x), np.uint8)
    if "faces" not in p.state:
        p.state["faces"] = [p.faces(name) for name in opt["bodies"]]
    for bit, tri in enumerate(p.state["faces"]):
        vertices, local = np.unique(tri, return_inverse=True)
        mesh = trimesh.Trimesh(f.x[vertices], local.reshape(-1,3), process=False)
        lo, hi = mesh.bounds
        cutoff = .95*p.dx
        near = np.flatnonzero(np.all((x >= lo-cutoff) & (x <= hi+cutoff), axis=1))
        for start in range(0, len(near), 512):
            ids = near[start:start+512]
            distance = mesh.nearest.on_surface(x[ids])[1]
            flags[ids[distance <= cutoff]] |= 1 << bit
    owned = np.zeros(count, np.uint8)
    np.bitwise_or.at(owned, labels, flags)
    owner = owned[labels]
    # One byte per slot per accepted frame; the video and the mass inventory share these exact labels.
    path = p.run / "coating_owner.tmp.npy"
    if p.index == 0:
        p.state["owner_map"] = np.lib.format.open_memmap(path, mode="w+", dtype="u1", shape=(len(p.tr.t), p.tr.nf))
    p.state["owner_map"][p.index] = 255
    p.state["owner_map"][p.index, f.active_fluid] = owner
    amounts = np.bincount(owner, weights=mass, minlength=len(OWNERS))
    connected = bool(np.any((owned & 3) == 3))
    two_sided = bool(not connected and np.any((owned & 3) == 1) and np.any((owned & 3) == 2))
    neck = None
    if connected:
        lower, upper = p.state["faces"][:2]
        bottom, top = f.x[lower,1].max(), f.x[upper,1].min()
        bins = int(np.floor((top-bottom)/p.dx+1e-10))
        if bins >= 3:
            bridge = (owner & 3) == 3
            # Exclude the two contact slabs. The narrowest interior slab gives an area-equivalent radius.
            volume, edges = np.histogram(x[bridge,1], bins=bins, range=(bottom,top),
                                         weights=mass[bridge]/p.case["physics"]["rho0"])
            neck = np.sqrt(np.min(volume[1:-1]/np.diff(edges)[1:-1])/np.pi)
            p.summary["minimum_connected_neck_radius_m"] = min(p.summary.get("minimum_connected_neck_radius_m",neck),neck)
    p.summary.setdefault("first_two_sided_separation_s", None)
    if two_sided and "last_connected_s" in p.state and p.summary["first_two_sided_separation_s"] is None:
        p.summary["first_two_sided_separation_s"] = f.t_s
    for k in ("break_last_connected_s", "break_first_separated_s"):
        p.summary.setdefault(k, None)
    if connected:
        p.state["last_connected_s"] = f.t_s
        p.summary.update(break_last_connected_s=None, break_first_separated_s=None)
    elif p.state.get("was_connected"):
        p.summary.update(break_last_connected_s=p.state["last_connected_s"], break_first_separated_s=f.t_s)
    p.state["was_connected"] = connected
    p.peak("max_partition_error_kg", abs(amounts.sum()-mass.sum()))
    if p.index == len(p.tr.t)-1:
        del p.state["owner_map"]
        path.replace(p.run / "coating_owner.npy")
        with (p.run / "coating_inventory.csv").open("w", newline="", encoding="ascii") as out:
            w = csv.writer(out)
            w.writerow(["slot", "owner", "mass_kg"])
            w.writerows((i, OWNERS[k], m) for i,k,m in zip(np.flatnonzero(f.active_fluid), owner, mass))
    return dict(components=count, bridge_connected=int(connected), bridge_neck_radius_m=neck,
                separated_residue_on_both_plates=int(two_sided), upper_transfer_fraction=amounts[2]/mass.sum(),
                upper_minus_lower_fraction=(amounts[2]-amounts[1])/mass.sum(),
                **{name+"_kg": m for name,m in zip(OWNERS,amounts)})


def _coating_pairs(summaries, options):
    by_arm = {(s["solver"], s["resolution"], s["arm"]):s for s in summaries}
    for row in summaries:
        row.update(swap_upper_fraction_difference=None, swap_dominant_side_reversed=None,
                   swap_majority_reversed=None)
    for (solver, level, arm), lower in by_arm.items():
        if not arm.endswith("_wettable_lower"):
            continue
        upper = by_arm.get((solver, level, arm.removesuffix("_lower")+"_upper"))
        if (upper is None or not np.isclose(lower["final_time_s"], upper["final_time_s"], rtol=1e-12, atol=1e-14)
                or any(s.get("break_first_separated_s") is None for s in (lower,upper))):
            continue
        delta = upper["final_upper_transfer_fraction"]-lower["final_upper_transfer_fraction"]
        flipped = lower["final_upper_minus_lower_fraction"] < 0 < upper["final_upper_minus_lower_fraction"]
        # Both plates can have more liquid than their opposite in their own
        # wettable arm while neither retains a majority of the full inventory.
        lower_fraction = lower["final_upper_transfer_fraction"]-lower["final_upper_minus_lower_fraction"]
        # Leave roundoff headroom when an even number of equal slots splits exactly in half.
        majority = min(lower_fraction, upper["final_upper_transfer_fraction"]) > .5+1e-12
        for s in (lower,upper):
            s.update(swap_upper_fraction_difference=delta, swap_dominant_side_reversed=flipped,
                     swap_majority_reversed=majority)


coating_swap.compare = _coating_pairs
