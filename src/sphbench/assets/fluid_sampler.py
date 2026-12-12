"""All coordinates and clearances are SI. Trimesh signed distance is positive inside."""
from dataclasses import dataclass

import numpy as np
import trimesh
from scipy.spatial import cKDTree


@dataclass
class Samples:
    x: np.ndarray
    volume_m3: float

    def particle_mass(self, density):
        if not len(self.x):
            raise ValueError("No fluid samples at this spacing and clearance")
        return density * self.volume_m3 / len(self.x)


def _lattice(bounds, dx):
    lo, hi = np.asarray(bounds, dtype=float)
    if dx <= 0 or not np.isfinite(dx) or not np.all(hi > lo):
        raise ValueError("Expected positive spacing and nonempty 3D bounds")
    n = np.maximum(1, np.floor((hi - lo) / dx + 1e-10).astype(int))
    axes = [(a + b) / 2 + dx * (np.arange(k) - (k - 1) / 2) for a, b, k in zip(lo, hi, n)]
    return np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)


def sample_box(bounds, dx):
    lo, hi = np.asarray(bounds)
    return Samples(_lattice(bounds, dx), float(np.prod(hi - lo)))


def sample_sphere(center, radius, dx):
    center = np.asarray(center)
    x = _lattice([center - radius, center + radius], dx)
    return Samples(x[np.linalg.norm(x - center, axis=1) <= radius], 4 * np.pi * radius**3 / 3)


def sample_ellipsoid(center, semiaxes, dx):
    """Clip an isotropic grid. Stretching sampled positions would bias the SPH stress."""
    center, axes = np.asarray(center, float), np.asarray(semiaxes, float)
    if axes.shape != (3,) or not np.isfinite(axes).all() or np.any(axes <= 0):
        raise ValueError("Expected three positive, finite ellipsoid semiaxes")
    x = _lattice([center - axes, center + axes], dx)
    return Samples(x[np.linalg.norm((x-center)/axes, axis=1) <= 1], 4*np.pi*np.prod(axes)/3)


def sample_spherical_shell(center, inner_radius, outer_radius, dx):
    if not 0 < inner_radius < outer_radius:
        raise ValueError("Shell radii must be positive and increasing")
    ball = sample_sphere(center, outer_radius, dx)
    x = ball.x[np.linalg.norm(ball.x-center, axis=1) >= inner_radius]
    return Samples(x, 4*np.pi*(outer_radius**3-inner_radius**3)/3)


def sample_bridge(center, radius, neck_radius, height, dx):
    """Y-axis bridge with a parabolic radial profile; its volume is integrated analytically."""
    if neck_radius <= 0 or neck_radius > radius or height <= 0:
        raise ValueError("Invalid bridge dimensions")
    center = np.asarray(center)
    extent = np.array([radius, height / 2, radius])
    x = _lattice([center - extent, center + extent], dx)
    offset = x - center
    delta = radius - neck_radius
    r = neck_radius + delta * (2 * offset[:, 1] / height)**2
    volume = np.pi * height * (neck_radius**2 + 2 * neck_radius * delta / 3 + delta**2 / 5)
    return Samples(x[np.hypot(offset[:, 0], offset[:, 2]) <= r], volume)


def sample_cylinder(center, radius, height, dx, axis=None):
    sample = sample_bridge(center, radius, radius, height, dx)
    if axis is None:
        return sample
    axis = np.asarray(axis, dtype=float)
    if axis.shape != (3,) or not np.isfinite(axis).all() or np.linalg.norm(axis) == 0:
        raise ValueError("Cylinder axis must be a finite nonzero vector")
    rotation = trimesh.geometry.align_vectors([0, 1, 0], axis/np.linalg.norm(axis))[:3, :3]
    return Samples((sample.x-center) @ rotation.T + center, sample.volume_m3)


def signed_distance(mesh, x, *, mesh_units=False):
    if not mesh.is_volume:
        raise ValueError("Signed clearance requires a closed outward-oriented solid")
    if not len(x):
        return np.empty(0)
    # Trimesh's closest-point predicates use absolute thresholds on products of edge dot
    # products. Work in mesh units to preserve face-interior clearances on SI micro-facets.
    unit = 1.
    if mesh_units:
        unit = np.median(mesh.edges_unique_length)
        origin = mesh.bounds.mean(axis=0)
        mesh = trimesh.Trimesh((mesh.vertices-origin)/unit, mesh.faces, process=False)
        x = (x-origin)/unit
    return unit*np.concatenate([trimesh.proximity.signed_distance(mesh, x[i:i+512]) for i in range(0, len(x), 512)])


def _clearance(value):
    if not np.isfinite(value) or value < 0:
        raise ValueError("Clearance must be finite and nonnegative")
    return value


def sample_in_mesh_sdf(mesh, dx, clearance=0):
    x = _lattice(mesh.bounds, dx)
    x = x[signed_distance(mesh, x) >= _clearance(clearance)]
    return Samples(x, len(x) * dx**3)


def sample_bath_avoiding_solids(bounds, solid_meshes, dx, clearance, *, radius=None, mesh_units=False):
    _clearance(clearance)
    x = _lattice(bounds, dx)
    if radius is not None:
        if radius <= 0:
            raise ValueError("Cylindrical bath needs a positive sampling radius")
        center = np.mean(bounds,axis=0)
        x = x[np.hypot(x[:,0]-center[0],x[:,2]-center[2]) <= radius]
    for mesh in solid_meshes:
        x = x[signed_distance(mesh, x, mesh_units=mesh_units) < -clearance]
    return Samples(x, len(x) * dx**3)


def sample_surface_film(mesh, face_mask, thickness, dx, clearance):
    _clearance(clearance)
    if dx <= 0 or thickness <= 0:
        raise ValueError("Film spacing and thickness must be positive")
    triangles = mesh.triangles[face_mask]
    normals = mesh.face_normals[face_mask]
    layers = max(1, round(thickness / dx))
    locations, directions = [], []
    for (a, b, c), normal in zip(triangles, normals):
        n = max(1, int(np.ceil(max(np.linalg.norm(b-a), np.linalg.norm(c-a), np.linalg.norm(c-b)) / dx)))
        u, v = np.triu_indices(n)
        points = a + (u[:, None] + 1/3) / n * (b-a) + (v[:, None] - u[:, None] + 1/3) / n * (c-a)
        locations.extend(points)
        directions.extend([normal] * len(points))
    if not locations:
        return Samples(np.empty((0, 3)), 0.0)
    tree = cKDTree(locations)
    keep, excluded = [], set()
    for i, p in enumerate(locations):
        if i not in excluded:
            keep.append(i)
            excluded.update(tree.query_ball_point(p, dx * 0.75))
    base, normals = np.asarray(locations)[keep], np.asarray(directions)[keep]
    x = np.vstack([base + (clearance + (k + .5) * thickness / layers) * normals for k in range(layers)])
    distance = -signed_distance(mesh, x)
    valid = (distance >= clearance) & (distance <= clearance + thickness + dx * 1e-8)
    volume = float(mesh.area_faces[face_mask].sum() * thickness * valid.mean())
    return Samples(x[valid], volume)
