"""Free-fluid force partition and mechanical pressure on native accepted states."""
import numpy as np
from scipy.spatial import cKDTree

from sphbench.drop_physics import _kernel, _slope


def lattice_sum(support):
    n = int(np.ceil(support))
    grid = np.indices((2*n+1,)*3) - n
    return _kernel(np.linalg.norm(grid, axis=0), support).sum()


def pair_zero(support=2.0):
    n = int(np.ceil(support))
    grid = np.indices((2*n+1,)*3) - n
    q = np.linalg.norm(grid, axis=0) / support
    weight = q**2 * np.maximum(1-q, 0)**2
    return np.sum(q*weight) / weight.sum()


def stress(x, mass, rho, phy, law):
    dx, rho0 = phy["diameter"], phy["rho0"]
    support = phy["surface_support_ratio"] * dx
    cutoff = law["cutoff"] * dx
    volume = mass / rho0
    req = (3 * volume.sum() / (4*np.pi))**(1/3)
    x = x - np.average(x, axis=0, weights=mass)
    radius = np.linalg.norm(x, axis=1)
    i, j = cKDTree(x).query_pairs(max(support, 2*dx, cutoff), output_type="ndarray").T
    bond = x[j] - x[i]
    length = np.linalg.norm(bond, axis=1)
    unit = bond / length[:, None]

    def kernel_sum(h):
        w = _kernel(length, h)
        return (volume * _kernel(0, h) + np.bincount(i, volume[j]*w, minlength=len(x))
                + np.bincount(j, volume[i]*w, minlength=len(x)))

    if rho is None or not np.isfinite(rho).all():
        rho = rho0 * kernel_sum(2*dx)
    eps = phy["surface_smoothing"]
    norm = lattice_sum(support/dx)
    deficit = np.maximum(0, 1-kernel_sum(support)/norm)
    u = np.maximum(0, deficit-law["deadzone"])
    a = phy["surface_tension"] * phy["surface_area_scale"]
    source = a * volume/dx * u/np.hypot(u, eps)
    derivative = _slope(length, support)/norm
    left, right = source[i]*volume[j]*derivative, source[j]*volume[i]*derivative
    small = (left*(deficit[i] < .05) + right*(deficit[j] < .05))
    if law["model"] == "pair":
        q = length/support
        # dE/dr; positive signed pressure below denotes repulsion.
        scale = a * 2*volume[i]*volume[j]/(volume[i]+volume[j])/dx
        cohesive = -scale * q*(q-pair_zero())*np.maximum(1-q, 0)**2/support
        small = np.zeros_like(cohesive)
    else:
        cohesive = left+right
    excess = np.maximum(rho/rho0-1, 0)
    p = phy["bulk_modulus"]*volume*np.where(excess < .002, excess**2/.004, excess-.001)
    compression = -(p[i]*volume[j]+p[j]*volume[i])*_slope(length, 2*dx)
    t = length/cutoff
    barrier = (phy["repulsion_modulus"] * 2*mass[i]*volume[j]/(mass[i]+mass[j])
               * np.maximum(1-t, 0)**2*(1+2*t)/(3*t*t*cutoff))

    core = 0.5*req
    mid = -np.einsum("ij,ij->i", x[i], unit)/length
    half = np.sqrt(np.maximum(0, mid**2+(core**2-radius[i]**2)/length**2))
    fraction = np.maximum(0, np.minimum(1, mid+half)-np.maximum(0, mid-half))
    virial = fraction*length/(4*np.pi*core**3)
    bulk, surf, repel, noise = [float(virial @ f) for f in (compression, cohesive, barrier, small)]
    pair_attraction = float(virial @ np.minimum(cohesive,0)) if law["model"] == "pair" else None
    pair_repulsion = float(virial @ np.maximum(cohesive,0)) if law["model"] == "pair" else None
    center = radius < 3.1*dx
    midpoint = (x[i]+x[j])/2
    rmid = np.linalg.norm(midpoint, axis=1)
    shell = (np.minimum(radius[i],radius[j]) > 4.5*dx) & (length < cutoff)
    cosine = np.einsum("ij,ij->i", unit[shell], midpoint[shell])/rmid[shell]
    # Tangential part of the pair virial over the equimolar area. Also give the
    # anisotropy with the normal part subtracted, and a local spherical measure.
    force_length = barrier[shell]*length[shell]
    area = 4*np.pi*req**2
    tangent = .5*(1-cosine**2)
    net = tangent-cosine**2
    shell_nodes = radius >= .8*req
    nn = cKDTree(x).query(x,k=2)[0][:,1]/dx
    edges = np.arange(36)*.2
    counts, _ = np.histogram(radius/dx, bins=edges)
    bins = (edges[:-1] >= 2) & (edges[1:] <= 5.6+1e-12)
    density = counts[bins]/np.diff(edges**3)[bins]
    core_deficit = deficit[center]
    return dict(
        pressure_Pa=bulk+surf+repel, bulk_Pa=bulk, surface_Pa=surf, repulsion_Pa=repel,
        pair_attraction_Pa=pair_attraction, pair_short_repulsion_Pa=pair_repulsion,
        deficit_lt005_surface_Pa=noise if law["model"]!="pair" else None,
        core_count=int(center.sum()), core_active_pct=100*np.mean(u[center]>0) if law["model"]!="pair" else None,
        core_max_D=float(core_deficit.max()), core_p99_D=float(np.percentile(core_deficit,99)),
        core_density_over_rest=float(np.mean(rho[radius < core])/rho0),
        gyration_over_Req=float(np.sqrt(np.average(radius**2,weights=mass))/req),
        shell_mid_pairs=int(((rmid>4.5*dx)&(length<cutoff)).sum()),
        shell_both_pairs=int(shell.sum()),
        shell_either_pairs=int(((np.maximum(radius[i],radius[j])>4.5*dx)&(length<cutoff)).sum()),
        shell_tangential_N_m=float(force_length @ tangent/area),
        shell_anisotropic_N_m=float(force_length @ net/area),
        shell_local_tangent_N_m=float((force_length/(4*np.pi*rmid[shell]**2)) @ tangent),
        shell_local_net_N_m=float((force_length/(4*np.pi*rmid[shell]**2)) @ net),
        shell_nn_dx=float(np.median(nn[shell_nodes])), shell_cv=float(density.std()/density.mean()),
    )
