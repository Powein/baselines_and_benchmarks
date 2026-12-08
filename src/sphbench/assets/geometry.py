from itertools import permutations

import numpy as np

EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
SUBTETS = np.array([[0, 4, 5, 6], [1, 4, 7, 8], [2, 5, 7, 9], [3, 6, 8, 9],
                    [4, 5, 6, 9], [4, 5, 7, 9], [4, 7, 8, 9], [4, 6, 8, 9]])


def volumes(x, tets):
    return np.linalg.det(x[tets[:, 1:]] - x[tets[:, :1]]) / 6


def positive(x, tets):
    tets = np.asarray(tets, dtype="<i8").copy()
    neg = volumes(x, tets) < 0
    tets[neg] = tets[neg][:, [1, 0, 2, 3]]
    return tets


def exterior(tets):
    faces = tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)
    _, first, freq = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    if np.any(freq > 2):
        raise ValueError("Non-manifold tetrahedral face")
    return faces[first[freq == 1]]


def subdivide(x, tets):
    """Split each P1 tetrahedron into eight straight cells sharing edge midpoints."""
    edges, ids = np.unique(np.sort(tets[:, EDGES], axis=2).reshape(-1, 2), axis=0, return_inverse=True)
    nodes = np.column_stack((tets, len(x) + ids.reshape(-1, 6)))
    x = np.vstack((x, x[edges].mean(axis=1)))
    return x, positive(x, nodes[:, SUBTETS].reshape(-1, 4))


def box_tets(lo, hi, cells=(1, 1, 1)):
    axes = [np.linspace(a, b, n + 1) for a, b, n in zip(lo, hi, cells)]
    x = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    grid = np.arange(len(x)).reshape(tuple(np.asarray(cells) + 1))
    stride = np.asarray(grid.strides) // grid.itemsize
    offsets = [[0, a, a + b, sum(stride)] for a, b, _ in permutations(stride)]
    cells = (grid[:-1, :-1, :-1].ravel()[:, None, None] + offsets).reshape(-1, 4)
    return x, positive(x, cells)


def sphere_tets(center, radius, cells):
    """Map a conforming cube grid onto a ball with a shared, closed triangulated skin."""
    center = np.asarray(center, dtype=float)
    if center.shape != (3,) or not np.isfinite(center).all():
        raise ValueError("A solid sphere needs a finite 3D center")
    if not isinstance(cells, int) or cells < 2 or not np.isfinite(radius) or radius <= 0:
        raise ValueError("A solid sphere needs a positive radius and at least two cells per axis")
    cube, tets = box_tets([-1]*3, [1]*3, [cells]*3)
    # Spherified cube. On each of the six boundary planes |x|²+|y|²+|z|² is one.
    b, c = np.roll(cube**2, 1, axis=1), np.roll(cube**2, 2, axis=1)
    x = radius * cube * np.sqrt(1 - (b+c)/2 + b*c/3) + center
    return x, tets


def quality(x, tets, min_altitude_m=0, min_volume_m3=1e-15, min_mean_ratio=0):
    v = volumes(x, tets)
    if not len(v) or not np.isfinite(v).all() or v.min() <= min_volume_m3:
        raise ValueError(f"Tetrahedral volume gate failed (minimum {v.min(initial=np.inf):g} m^3)")
    f = x[exterior(tets)]
    lengths = np.linalg.norm(f - np.roll(f, 1, axis=1), axis=2)
    area2 = np.linalg.norm(np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]), axis=1)
    altitude = area2 / lengths.max(axis=1)
    if not np.isfinite(altitude).all() or altitude.min() <= min_altitude_m:
        raise ValueError(f"Collision triangle altitude gate failed ({altitude.min():g} m)")
    edge_sum = np.zeros(len(tets))
    for i, j in EDGES:
        edge_sum += ((x[tets[:, i]] - x[tets[:, j]])**2).sum(axis=1)
    mean_ratio = 12 * (3*v)**(2/3) / edge_sum
    if mean_ratio.min() <= min_mean_ratio:
        raise ValueError(f"Tetrahedral mean-ratio gate failed ({mean_ratio.min():g})")
    return dict(min_volume_m3=float(v.min()), max_volume_m3=float(v.max()), volume_m3=float(v.sum()),
                min_mean_ratio=float(mean_ratio.min()), p05_mean_ratio=float(np.percentile(mean_ratio, 5)),
                min_edge_m=float(lengths.min()), min_altitude_m=float(altitude.min()))
