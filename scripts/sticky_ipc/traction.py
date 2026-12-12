"""Evaluate IPC Toolkit's normal term on prescribed P1 poses, in the isolated worker env."""
import sys

import ipctk as ipc
import numpy as np


def evaluate(data):
    ipc.set_num_threads(1)
    faces = data["faces"]
    mesh = ipc.CollisionMesh.build_from_full_mesh(data["rest"], ipc.edges(faces), faces)
    groups = data["groups"]
    mesh.can_collide = ipc.make_vertex_patches_filter(groups[mesh.to_full_vertex_id()])
    xyz, radii = data["xyz"], data["radii"]
    forces = np.zeros((len(xyz), len(radii), 2))
    left = groups == groups[0]
    for i, pose in enumerate(xyz):
        skin = mesh.vertices(pose)
        gap = np.min(pose[~left, 0])-np.max(pose[left, 0])
        for j, da in enumerate(radii):
            if da < gap:
                continue
            normal = ipc.NormalAdhesionPotential(da/2, da, float(data["young"]), 1.)
            for k, mode in enumerate((ipc.NormalCollisions.IPC, ipc.NormalCollisions.IMPROVED_MAX_APPROX)):
                contacts = ipc.NormalCollisions()
                contacts.use_area_weighting = True
                contacts.collision_set_type = mode
                contacts.build(mesh, skin, da)
                if not contacts.empty():
                    g = mesh.to_full_dof(normal.gradient(contacts, mesh, skin)).reshape(-1, 3)
                    forces[i, j, k] = .5*(g[~left, 0].sum()-g[left, 0].sum())
    if not np.isfinite(forces).all():
        raise ValueError("Nonfinite IPC traction")
    return forces


if __name__ == "__main__":
    if ipc.__version__ != "1.6.1":
        raise RuntimeError("Expected ipctk==1.6.1")
    with np.load(sys.argv[1]) as data:
        np.save(sys.argv[2], evaluate(data))
