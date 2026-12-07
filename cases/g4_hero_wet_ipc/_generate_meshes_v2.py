"""Build the V2 open-cell foam and two rubber duck P1 assets (field units mm)."""
import argparse
from pathlib import Path

import numpy as np
import pymeshfix
import pymeshlab
import tetgen
import trimesh
from scipy.optimize import linprog, minimize

from sphbench.assets.geometry import EDGES, exterior, positive, quality, volumes


def smooth_intersection(a, b, rounding):
    return f"(0.5*(({a})+({b})+sqrt((({a})-({b}))^2+{rounding**2})))"


def improve_slivers(x, t):
    """Raise the minimum signed mean ratio of a vertex star with bounded vertex motion (mm)."""
    initial = x.copy()

    def edge_norm_squared(cells):
        return np.sum((x[cells[:, EDGES[:, 0]]] - x[cells[:, EDGES[:, 1]]])**2, axis=(1, 2))

    def merit(cells):
        v = volumes(x, cells)
        return np.sign(v)*12*(3*np.abs(v))**(2/3)/edge_norm_squared(cells)

    for _ in range(5):
        score = merit(t)
        for cell in np.flatnonzero(score < .13)[np.argsort(score[score < .13])]:
            for node in t[cell]:
                star = t[(t == node).any(axis=1)]
                before, origin = merit(star).min(), x[node].copy()
                if before >= .13:
                    continue
                scale = edge_norm_squared(star)**1.5
                v = volumes(x, star)/scale
                slopes = []
                for axis in np.eye(3):
                    x[node] = origin+axis
                    slopes.append(volumes(x, star)/scale-v)
                x[node] = origin
                # Volume is affine in one vertex. Maximise the minimum normalised
                # signed volume, then check the actual quality with updated edges.
                delta = initial[node]-origin
                bounds = [*zip(delta-.22, delta+.22), (None, None)]
                fit = linprog([0., 0., 0., -1.], A_ub=np.column_stack((-np.array(slopes).T, np.ones(len(v)))),
                              b_ub=v, bounds=bounds, method="highs")
                if fit.success:
                    x[node] = origin+fit.x[:3]
                    if merit(star).min() <= before:
                        x[node] = origin
        if merit(t).min() >= .10:
            break


def improve_skin(x, t):
    """Limit the global contact-scale penalty from short surface facets (mm)."""
    skin = exterior(t)

    def altitude(faces):
        q = x[faces]
        area2 = np.linalg.norm(np.cross(q[:, 1]-q[:, 0], q[:, 2]-q[:, 0]), axis=1)
        edge = np.linalg.norm(q-np.roll(q, 1, axis=1), axis=2).max(axis=1)
        return area2/edge

    target = .28
    nodes = np.unique(skin[altitude(skin) < target])
    if not len(nodes):
        return
    before = x[nodes].copy()
    faces = skin[np.isin(skin, nodes).any(axis=1)]
    star = t[np.isin(t, nodes).any(axis=1)]

    def constraints(move):
        x[nodes] = before+move.reshape(-1, 3)
        edges = x[star[:, EDGES[:, 0]]] - x[star[:, EDGES[:, 1]]]
        v = volumes(x, star)
        ratio = np.sign(v)*12*(3*np.abs(v))**(2/3)/np.sum(edges**2, axis=(1, 2))
        return np.r_[altitude(faces)-target, ratio-.115]

    fit = minimize(lambda d: d@d, np.zeros(before.size), jac=lambda d: 2*d, method="SLSQP",
                   bounds=[(-.4,.4)]*before.size, constraints=[dict(type="ineq", fun=constraints)],
                   options=dict(ftol=1e-10, maxiter=120))
    if not fit.success or constraints(fit.x).min() < -1e-6:
        raise ValueError(f"Could not improve surface altitude: {fit.message}")


def foam(output):
    # One gyroid labyrinth intersects both bearing faces and the rounded outer rim.
    phase = 2*np.pi/13.7
    a, b, c = (f"({phase}*{axis}+({offset}))" for axis, offset in zip("xyz", (.41, .82, -.35)))
    g = f"(sin({a})*cos({b})+sin({b})*cos({c})+sin({c})*cos({a}))"
    rim = smooth_intersection("sqrt(x*x+z*z)-32.8", "abs(y-7.1)-7.1", 3.2)
    field = smooth_intersection(rim, f"(2.3*(0.26-{g}))", .85)
    ms = pymeshlab.MeshSet()
    ms.create_implicit_surface(expr=field, voxelsize=.34, minx=-34., maxx=34.,
                               miny=-1., maxy=15.2, minz=-34., maxz=34.)
    ms.apply_coord_taubin_smoothing(stepsmoothnum=5)
    ms.meshing_isotropic_explicit_remeshing(iterations=9, targetlen=pymeshlab.PureValue(1.54),
                                            featuredeg=90)
    ms.apply_coord_laplacian_smoothing(stepsmoothnum=2, cotangentweight=False)
    surf = ms.current_mesh()
    vertices, faces = pymeshfix.clean_from_arrays(surf.vertex_matrix(), surf.face_matrix())
    original = trimesh.Trimesh(vertices, faces)
    shell = max(original.split(only_watertight=False), key=lambda part: part.area)
    shell.fix_normals()
    if not shell.is_volume:
        raise ValueError("Foam has an open boundary")
    tet = tetgen.TetGen(shell.vertices, np.asarray(shell.faces, dtype=np.int32))
    x, t, *_ = tet.tetrahedralize(order=1, nobisect=True, minratio=1.65, mindihedral=8,
                                 fixedvolume=True, maxvolume=2.6, quiet=True)
    t = positive(x, t)
    improve_slivers(x, t)
    improve_skin(x, t)
    x[:, 1] -= x[:, 1].min()
    x *= .001
    info = quality(x, t, min_mean_ratio=.08, min_altitude_m=.00026)
    skin = trimesh.Trimesh(x, exterior(t))
    skin.remove_unreferenced_vertices()
    check = pymeshlab.MeshSet()
    check.add_mesh(pymeshlab.Mesh(x*1000, exterior(t)))
    check.compute_selection_by_self_intersections_per_face()
    if (check.current_mesh().selected_face_number() or not skin.is_volume or skin.body_count != 1 or
            skin.euler_number != shell.euler_number or (2-skin.euler_number)//2 < 35 or
            not np.isclose(info["volume_m3"], shell.volume*1e-9, rtol=.005, atol=1e-16)):
        raise ValueError("TetGen changed the pore topology or volume")
    print(len(t), len(skin.faces), skin.euler_number, info, flush=True)
    np.savez_compressed(output/"sponge_v2.npz", x=x, tets=t.astype(np.int32))


def ducks(output):
    with np.load(Path(__file__).with_name("duck.npz"), allow_pickle=False) as data:
        x, t = data["x"], data["tets"]
    centers = x[exterior(t)].mean(axis=1)*1000
    u, v, w = centers.T
    paint = np.full(len(u), 3, dtype=np.int32)
    paint[(u > 2.03) & (v > 2.1)] = 4
    paint[((u-1.46)**2 + (v-2.96)**2 < .29**2) & (np.abs(w) > .55)] = 5
    for name, scale in (("duck_large", 3.7), ("duck_small", 3.05)):
        quality(x*scale, t, min_mean_ratio=.04)
        np.savez_compressed(output/(name+"_v2.npz"), x=x*scale, tets=t, coating=paint)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path, help="directory for a newly remeshed realisation")
    output = cli.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    ducks(output)
    foam(output)
