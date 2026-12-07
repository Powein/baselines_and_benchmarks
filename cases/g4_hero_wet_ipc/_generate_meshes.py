"""Regenerate the two bundled P1 assets. Implicit fields and meshing lengths use mm."""
import argparse
from pathlib import Path

import numpy as np
import pymeshfix
import pymeshlab
import tetgen
import trimesh

from sphbench.assets.geometry import exterior, positive, quality


def ellipsoid(cx, cy, rx, ry, rz):
    return f"{min(rx, ry, rz)}*(sqrt(((x-({cx}))/{rx})^2+((y-({cy}))/{ry})^2+(z/{rz})^2)-1)"


def make_mesh(name, field, lo, hi, voxel, edge):
    ms = pymeshlab.MeshSet()
    ms.create_implicit_surface(expr=field, voxelsize=voxel, minx=lo[0], miny=lo[1],
                               minz=lo[2], maxx=hi[0], maxy=hi[1], maxz=hi[2])
    ms.apply_coord_taubin_smoothing(stepsmoothnum=5)
    ms.meshing_isotropic_explicit_remeshing(iterations=9, targetlen=pymeshlab.PureValue(edge),
                                            featuredeg=90)
    ms.apply_coord_laplacian_smoothing(stepsmoothnum=1 if name == "duck" else 2, cotangentweight=False)
    surf = ms.current_mesh()
    vertices, faces = pymeshfix.clean_from_arrays(surf.vertex_matrix(), surf.face_matrix())
    mesh = trimesh.Trimesh(vertices, faces)
    # The dome cut can separate small islands outside the connected foam skeleton.
    mesh = max(mesh.split(only_watertight=False), key=lambda part: part.area)
    mesh.fix_normals()
    if not mesh.is_volume:
        raise ValueError(f"Open implicit surface for {name}")
    tet = tetgen.TetGen(mesh.vertices, mesh.faces.astype(np.int32))
    x, t, *_ = tet.tetrahedralize(order=1, minratio=1.65, mindihedral=8, nobisect=True,
                                 fixedvolume=True, maxvolume=.35*edge**3, quiet=True)
    x[:, 1] -= x[:, 1].min()
    x *= .001
    t = positive(x, t)
    info = quality(x, t, min_mean_ratio=.04)
    shell = trimesh.Trimesh(x, exterior(t))
    if not shell.is_volume or shell.euler_number != mesh.euler_number or not np.isclose(
            info["volume_m3"], mesh.volume*1e-9, rtol=1e-6, atol=1e-16):
        raise ValueError(f"Tetrahedralization changed {name} volume or pore topology")
    if name == "duck":
        # Broaden the waterplane while preserving the original head and beak.
        belly = np.clip((2.65 - x[:, 1]*1000) / 1.20, 0., 1.)
        x[:, 2] *= 1. + .80*belly**2*(3. - 2.*belly)
        info = quality(x, t, min_mean_ratio=.04)
    print(name, len(t), len(shell.faces), shell.euler_number, info, flush=True)
    np.savez_compressed(Path(__file__).with_name(name + ".npz"), x=x, tets=t.astype(np.int32))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--only", choices=("sponge", "duck"))
    args = cli.parse_args()
    body = ellipsoid(-.32, 1.13, 2.48, 1.13, 1.48)
    head = ellipsoid(1.02, 2.67, 1.13, 1.10, 1.02)
    bill = ellipsoid(2.17, 2.53, 1.20, .45, .74)
    tail = ellipsoid(-2.28, 1.78, .75, .55, .72)
    if args.only != "sponge":
        make_mesh("duck", f"min(min({body},{head}),min({bill},{tail}))",
                  [-3.5, -.5, -2], [3.9, 4.3, 2], .10, .42)

    # Solid labyrinth of a gyroid intersected with a half ellipsoid. A phase
    # offset leaves openings on the bearing face as well as on the curved skin.
    x, y, z = "(0.86*x+0.4)", "(0.86*y+0.75)", "(0.86*z-0.35)"
    gyroid = f"sin({x})*cos({y})+sin({y})*cos({z})+sin({z})*cos({x})"
    dome = "8*(sqrt((x/9.4)^2+(y/8)^2+(z/8.6)^2)-1)"
    # Round the cut ends of exposed ligaments before meshing.
    cut = f"max({dome},-y)"
    pore = f"(0.25-({gyroid}))"
    field = f"0.5*(({cut})+{pore}+sqrt((({cut})-{pore})^2+0.36))"
    if args.only != "duck":
        make_mesh("sponge", field, [-10.1, -.8, -9.3], [10.1, 8.7, 9.3], .19, .78)
