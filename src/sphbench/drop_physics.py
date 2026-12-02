"""Equilibrium drop shape and mechanical stress diagnostics in SI units."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.spatial import cKDTree


def sessile_equilibrium(volume, density, gravity, gamma, theta_deg):
    """Shoot the Bashforth–Adams meridian to the Young angle at the specified volume."""
    if gamma == 0 or not 0 < theta_deg < 180:
        return None, None, None
    theta = np.deg2rad(theta_deg)
    # Scale by apex curvature radius, with z positive downwards from the apex.
    def profile(apex_radius):
        bond = density * abs(gravity) * apex_radius**2 / gamma

        def derivative(phi, state):
            r, z, _ = state
            sin = np.sin(phi)
            curvature = 2 + bond*z - sin/r
            return np.array([np.cos(phi), sin, np.pi*r*r*sin]) / curvature

        eps = min(1e-5, theta/100)
        sol = solve_ivp(derivative, (eps, theta), [eps, eps**2/2, np.pi*eps**4/4],
                        rtol=2e-9, atol=1e-12)
        if not sol.success:
            raise ValueError("Sessile equilibrium integration failed")
        r, z, v = sol.y[:, -1]
        return r*apex_radius, z*apex_radius, v*apex_radius**3

    cos = np.cos(theta)
    spherical = (3*volume/(np.pi*(1-cos)**2*(2+cos)))**(1/3)
    hi = spherical
    for _ in range(40):
        if profile(hi)[2] >= volume:
            break
        hi *= 2
    apex = brentq(lambda a: profile(a)[2]-volume, spherical*.01, hi, xtol=spherical*1e-10)
    radius, height, _ = profile(apex)
    return height, radius, np.degrees(2*np.arctan2(height, radius))


def _kernel(d, support):
    q = d/support
    return 8/(np.pi*support**3)*np.where(q < .5, 1+q*q*(-6+6*q), 2*np.maximum(1-q, 0)**3)


def _slope(d, support):
    q = d/support
    return 8/(np.pi*support**4)*np.where(q < .5, q*(-12+18*q), -6*np.maximum(1-q, 0)**2)


def central_stress(x, mass, rho, phy, *, repulsion_cutoff_ratio=None):
    """Volume-average the fractions of pair bonds inside the central ball of radius 0.5 Req.

    This reconstructs the deficit surface force, one-sided pressure and radial
    repulsion from the accepted material. Phase 2R-1 and the signed Newton default
    use zero dead zone and 0.80 dx. S90 archives specify their overrides. When those laws change,
    update this probe and sphandipc/benchmarks/wet_contact_visual/m2_measure.py
    together and compare their free-drop stress terms at zero incremental bulk modulus.
    Gas pressure is zero. The outer shell comprises centres at r >= 0.8 Req.
    """
    if phy.get("incremental_bulk_modulus", 0):
        raise ValueError("Central stress requires accepted incremental pressure for nonzero incremental bulk modulus")
    dx, rho0 = phy["diameter"], phy["rho0"]
    vol = mass/rho0
    req = (3*vol.sum()/(4*np.pi))**(1/3)
    centered = x-np.average(x, axis=0, weights=mass)
    radius = np.linalg.norm(centered, axis=1)
    support = phy["surface_support_ratio"]*dx
    if repulsion_cutoff_ratio is None:
        repulsion_cutoff_ratio=phy.get("repulsion_cutoff_ratio", .8)
    if not np.isfinite(repulsion_cutoff_ratio) or repulsion_cutoff_ratio <= 0:
        raise ValueError("Expected a finite positive repulsion cutoff ratio")
    cutoff = repulsion_cutoff_ratio*dx
    i, j = cKDTree(x).query_pairs(max(support, 2*dx, cutoff), output_type="ndarray").T
    bond = centered[j]-centered[i]
    length = np.linalg.norm(bond, axis=1)
    if np.any(length == 0):
        raise ValueError("Coincident fluid centres have undefined virial forces")

    def kernel_sum(weights, cutoff):
        kernel = _kernel(length, cutoff)
        return (weights*_kernel(0, cutoff)
                + np.bincount(i, weights=weights[j]*kernel, minlength=len(x))
                + np.bincount(j, weights=weights[i]*kernel, minlength=len(x)))

    if rho is None or not np.isfinite(rho).all():
        # A native initial state has no accepted density yet. This is its free-fluid SPH sum.
        rho = kernel_sum(mass, 2*dx)
    ratio = rho/rho0
    t = length/cutoff
    repulsion = (phy["repulsion_modulus"]*2*mass[i]*vol[j]/(mass[i]+mass[j])
                 *np.maximum(1-t, 0)**2*(1+2*t)/(3*t*t*cutoff))
    excess = np.maximum(ratio-1, 0)
    bulk = vol*phy["bulk_modulus"]*np.where(excess < .002, excess**2/.004, excess-.001)
    compression = -(bulk[i]*vol[j]+bulk[j]*vol[i])*_slope(length, 2*dx)
    n = int(np.ceil(support/dx))
    grid = np.indices((2*n+1,)*3)-n
    normalization = _kernel(dx*np.linalg.norm(grid, axis=0), support).sum()*dx**3
    deficit = np.maximum(0, 1-phy.get("surface_deficit_deadzone",0.)-kernel_sum(vol, support)/normalization)
    surface_weight = (phy["surface_tension"]*phy["surface_area_scale"]*vol/dx
                      *deficit/np.hypot(deficit, phy["surface_smoothing"]))
    surface = (surface_weight[i]*vol[j]+surface_weight[j]*vol[i])*_slope(length, support)/normalization

    core = .5*req
    mid = -np.einsum("ij,ij->i", centered[i], bond)/length**2
    half = np.sqrt(np.maximum(0, mid**2+(core**2-radius[i]**2)/length**2))
    fraction = np.maximum(0, np.minimum(1, mid+half)-np.maximum(0, mid-half))
    weight = length*fraction/(4*np.pi*core**3)
    fields = [float(np.sum(weight*forces)) for forces in (compression, surface, repulsion)]
    inside, shell = radius < core, radius >= .8*req
    core_mean = np.mean(ratio[inside]) if inside.any() else None
    shell_mean = np.mean(ratio[shell]) if shell.any() else None
    return dict(central_virial_pressure_Pa=sum(fields), virial_compression_Pa=fields[0],
                virial_surface_Pa=fields[1], virial_repulsion_Pa=fields[2], core_density_over_rho0=core_mean,
                shell_density_over_rho0=shell_mean, shell_to_core_density_ratio=shell_mean/core_mean
                if shell_mean is not None and core_mean else None)
