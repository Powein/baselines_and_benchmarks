"""Common SI material, cameras and inlet construction for the benchmark catalog."""
import math

import numpy as np


def scene(case_id, description, resolution, diameters, dt, duration, bounds, arms, probe, *, refine_dt=False):
    resolutions = {level: {"diameter": d, "dhat": .3*d} for level, d in zip(("base", "standard", "fine"), diameters)}
    dx = resolutions[resolution]["diameter"]
    if isinstance(dt, (tuple, list)):
        dt = dict(zip(resolutions, dt, strict=True))[resolution]
    elif refine_dt:
        dt /= {"base":1, "standard":2, "fine":4}[resolution]
    return dict(case_id=case_id, description=description, baseline_arm=next(iter(arms)), arms=arms,
                resolutions=resolutions,
                physics=dict(solver="joint", joint_solid="p1", rho0=1000., nu=1e-6, bulk_modulus=200000.,
                             repulsion_modulus=50000., incremental_bulk_modulus=0., surface_tension=.072,
                             # Native export writes the material qualified with the signed Newton operator.
                             # Update the case overrides alongside the solver defaults and wet material preset.
                             equilibrium_angles=[90.], surface_support_ratio=3., surface_smoothing=.05,
                             surface_deficit_deadzone=0., repulsion_cutoff_ratio=.80,
                             surface_area_scale=4.67, wetting_reference_area=False, solid_contact_model="material",
                             kappa=1e7, fluid_solid_pressure=2560., fluid_solid_activation="wall_peak",
                             friction=0., friction_epsv=.01, gravity=-9.81, newton_tol=1e-5, max_newton=80,
                             ccd_tol=1e-9, adaptive_cfl=False, threads=1),
                fluid=[], solids=[], emitters=[], outflows=[], probes=probe,
                preflight=dict(min_fluid_clearance_m=.28*dx, max_rest_force_N=1e-6),
                stages=[dict(name="advance", dt_s=dt, duration_s=duration)],
                visualization=dict(bounds_m=bounds, views=["xy", "iso", "xz"], preview_fps=24,
                                   playback_s=5., keyframe_times_s=[duration*f/5 for f in range(6)]))


def wall(name, shape, **fields):
    return dict(name=name, kind="wall", shape=shape, **fields)


def armadillo(resolution, young_Pa, **pose):
    return dict(name="armadillo", kind="tet", shape="asset", asset="stanford_armadillo",
                variant="base" if resolution == "base" else "standard", density_kg_m3=1050.,
                young_Pa=young_Pa, poisson=.38, coating_id=1, fixed=False, **pose)


def p1_coating_arms():
    """Keep the standard asset and liquid clock, using the same macro cells at first order."""
    return {"p1_hydrophilic": {"physics.joint_solid": "p1"},
            "p1_hydrophobic": {"physics.joint_solid": "p1", "physics.equilibrium_angles.1": 135.}}


def disk_capacity(dx, radius, duration, speed):
    grid = range(-math.floor(radius/dx), math.floor(radius/dx)+1)
    layer = sum((i*dx)**2 + (j*dx)**2 <= radius**2*(1+1e-14) for i in grid for j in grid)
    return layer * (math.ceil(duration*speed/dx)+1)


def nozzle(spec, name, dx, origin, normal, speed, radius, max_speed=None):
    n = np.asarray(normal, float)
    length_n = np.linalg.norm(n)
    if n.shape != (3,) or not np.isfinite(length_n) or length_n == 0:
        raise ValueError("Nozzle needs a finite nonzero normal")
    n = n / length_n
    seed = np.eye(3)[np.argmin(np.abs(n))]
    tangent = seed - np.dot(seed,n)*n
    tangent /= np.linalg.norm(tangent)
    duration = spec["stages"][0]["duration_s"]
    capacity = disk_capacity(dx, radius, duration, max_speed or speed)
    pool = name+"_water"
    spec["fluid"].append(dict(name=pool, shape="reserve", slots=capacity, parking_m=origin))
    spec["emitters"].append(dict(shape="disk", origin=origin, normal=n.tolist(), tangent=tangent.tolist(),
                                 p1=radius, p2=0., velocity=(speed*n).tolist(), t_start=0., t_end=duration,
                                 spacing=dx, clearance=.55*dx, recycle=1, pool=pool))
    length = .0016
    center = np.array(origin) - (.5*length+.6*dx)*n
    spec["solids"].append(wall(name, "tube", radius=radius+.45*dx, outer_radius=radius+.95*dx,
                               sections=16, height=length, cap_thickness_m=.3*length, center=center.tolist(), axis=n.tolist()))


def drain(spec, lo, hi):
    spec["outflows"].append(dict(kind="outside_aabb", min=lo, max=hi, t_start=0., t_end=spec["stages"][0]["duration_s"]))
