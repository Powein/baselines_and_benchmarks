"""Render archived sponge frames with Mitsuba 3 and PyMCubes (optional, CPU only)."""
import argparse
from pathlib import Path
import tempfile

import drjit as dr
import mcubes
import mitsuba as mi
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
import trimesh

from sphbench.io import read_json
from sphbench.trajectory import Trajectory


def liquid_skin(x, volumes, dx, *, bounds=None, cells_per_dx=4):
    # In mm. Clip only outside the camera stage. Trilinearly deposit the full
    # represented volume before filtering. Detached single particles survive.
    step = dx / cells_per_dx
    lo, hi = (np.array([-16., -5., -14.]), np.array([16., 35., 16.])) if bounds is None else bounds
    keep = ((x > lo + dx) & (x < hi - dx)).all(axis=1)
    points = (x[keep] - lo) / step
    lower = np.floor(points).astype(int)
    frac = points - lower
    grid = np.zeros(np.ceil((hi - lo)/step).astype(int) + 1, dtype=np.float32)
    mist = np.zeros_like(grid)
    sparse = cKDTree(points).query_ball_point(points, 1.55*dx/step, return_length=True) <= 5
    for offset in np.ndindex(2, 2, 2):
        weight = np.prod(np.where(offset, frac, 1. - frac), axis=1)
        cell = lower + offset
        volume = weight * volumes[keep] / step**3
        np.add.at(grid, tuple(cell.T), volume)
        np.add.at(mist, tuple(cell[sparse].T), volume[sparse])
    gaussian_filter(grid, sigma=.70*dx/step, output=grid)
    gaussian_filter(mist, sigma=.40*dx/step, output=mist)
    # A narrower kernel keeps individual spray particles in the rendered surface.
    np.maximum(grid/.45, mist/.30, out=grid)
    vertices, faces = mcubes.marching_cubes(grid, 1.)
    mesh = trimesh.Trimesh(vertices*step + lo, faces, process=False)
    if mesh.volume < 0:
        mesh.invert()
    return mesh


def pigment(color, roughness):
    return dict(type="roughplastic", alpha=roughness, int_ior=1.42, diffuse_reflectance=dict(type="srgb", color=color))


def shot(run, time_s, output, width, samples, camera="scene"):
    tr = Trajectory(run/"standard_trajectory")
    idx = int(np.abs(tr.t - time_s).argmin())
    if abs(tr.t[idx] - time_s) > 1e-10:
        raise ValueError(f"No accepted frame at {time_s} s")
    frame = tr.frame(idx)
    case = read_json(run/"case_bundle/case.json")
    tri, info = tr.data["tri"], tr.info
    xyz = frame.x*1000
    colors = case["visualization"]["body_colors"]
    finishes = case["visualization"]["coating_colors"]
    floor_mm = 1000*case["probes"]["duck_motion"]["floor_y_m"]
    transform = mi.ScalarTransform4f
    if camera == "well":
        eye = transform.look_at(origin=[3.0, 6.3+floor_mm, 13.2], target=[0., 3.85+floor_mm, -2.1], up=[0., 1., 0.])
        height, fov = round(width*.66), 38.
    elif camera == "duck":
        # Keep gravity vertical. Frame the real beak in profile as the free body turns.
        duck = next(g for g in info["groups"] if g["name"] == "duck")
        body = slice(duck["start"], duck["start"]+duck["count"])
        center = np.average(xyz[body], weights=tr.data["mass"][body], axis=0)
        bill_skin = tri[(tr.data["body_id"][tri[:, 0]] == duck["id"]) & (tr.data["surface_material"] == 3)]
        bill = xyz[np.unique(bill_skin)].mean(axis=0)
        side = np.array([center[2]-bill[2], 0., bill[0]-center[0]])
        if np.linalg.norm(side) < 1e-6:
            side = np.array([0., 0., 1.])
        side /= np.linalg.norm(side)
        if side[2] < 0.:
            side *= -1.
        distance = 12.8
        if abs(center[0]) < 11.8 and abs(side[0]) > 1e-6:
            distance = min(distance, (np.copysign(11.8, side[0])-center[0])/side[0])
        eye = transform.look_at(origin=center+distance*side+[0., 2.4, 0.], target=center, up=[0., 1., 0.])
        height, fov = round(width*.66), np.degrees(2*np.arctan2(3.55, distance))
    else:
        eye = transform.look_at(origin=[9., 23., 90.], target=[0., 16.1, 0.], up=[0., 1., 0.])
        height, fov = round(width*1.12), 24.
    config = dict(type="scene", integrator=dict(type="path", max_depth=10, rr_depth=6),
                  sensor=dict(type="perspective", to_world=eye, fov=fov, fov_axis="y",
                              sampler=dict(type="independent", sample_count=samples),
                              film=dict(type="hdrfilm", width=width, height=height,
                                        rfilter=dict(type="gaussian"))),
                  sky=dict(type="constant", radiance=dict(type="rgb", value=[.44, .50, .56])))
    def light(at, size, strength):
        direction = transform.look_at(origin=at, target=[0., 12., 0.], up=[0., 1., 0.])
        return dict(type="rectangle", to_world=direction @ transform.scale([*size, 1.]),
                    emitter=dict(type="area", radiance=dict(type="rgb", value=strength)))
    config["key"] = light([-27, 53, 37], [18, 16], [7., 6.7, 6.4])
    config["fill"] = light([34, 23, 38], [8, 13], [3.4, 3.5, 3.6])
    if camera in ("well", "duck"):
        config["aperture_fill"] = light([-13, 8+floor_mm, 21], [5, 5], [2.4, 2.3, 2.2])
    config["ground"] = dict(type="rectangle", to_world=transform.translate([0, floor_mm-.4, 0])
                            @ transform.rotate([1,0,0], -90) @ transform.scale([1500,1500,1]),
                            bsdf=dict(type="diffuse", reflectance=dict(type="rgb", value=[.40,.46,.48])))
    config["backdrop"] = dict(type="rectangle", to_world=transform.translate([0,22,-52])
                              @ transform.scale([200,100,1]),
                              bsdf=dict(type="diffuse", reflectance=dict(type="rgb", value=[.58,.66,.70])))
    with tempfile.TemporaryDirectory() as tmp:
        def add(name, mesh, material, smooth):
            file = Path(tmp)/(name + ".ply")
            mesh.export(file)
            config[name] = dict(type="ply", filename=str(file), face_normals=not smooth, bsdf=material)

        owner = tr.data["body_id"][tri[:,0]]
        coating = tr.data["surface_material"]
        for group in info["groups"]:
            name, gid = group["name"], group["id"]
            skin = tri[owner == gid]
            if not len(skin):
                continue
            # All pigments on a duck share its original surface normals.
            full = trimesh.Trimesh(xyz, skin, process=False)
            for coat in np.unique(coating[owner == gid]):
                faces = tri[(owner == gid) & (coating == coat)]
                if name == "tray":
                    # A clear viewing window in the front apron exposes the well.
                    # The exported collider and all simulated positions remain intact.
                    front = (xyz[faces,2] > 0.).all(axis=1) & (xyz[faces,1].max(axis=1) < xyz[skin,1].max())
                    if front.any():
                        wnodes, wfaces = np.unique(faces[front], return_inverse=True)
                        window = trimesh.Trimesh(xyz[wnodes], wfaces.reshape(-1,3), process=False)
                        add("tray_window" if coat == 0 else f"tray_window_{coat}", window, dict(type="null"), False)
                    faces = faces[~front]
                    if not len(faces):
                        continue
                nodes, local = np.unique(faces, return_inverse=True)
                mesh = trimesh.Trimesh(xyz[nodes], local.reshape(-1,3), vertex_normals=full.vertex_normals[nodes],
                                       process=False)
                color = finishes.get(str(coat), colors[name]).lstrip("#")
                rgb = [int(color[i:i+2],16)/255 for i in (0,2,4)]
                bsdf = pigment(rgb, .20 if name=="duck" else .48)
                if name == "tray":
                    bsdf = dict(type="twosided", material=bsdf)
                add(f"{name}_{coat}", mesh, bsdf, name not in ("tray","platen"))

        ids = np.flatnonzero(frame.active_fluid)
        dx = info["dx_m"]*1000
        volume = tr.data["mass"][ids]/case["physics"]["rho0"]*1e9
        fluid = liquid_skin(xyz[ids], volume, dx)
        add("water", fluid, dict(type="roughdielectric", int_ior=1.333, alpha=.035,
                                specular_transmittance=dict(type="rgb", value=[.56,.90,.96])), True)
        result = mi.render(mi.load_dict(config), seed=19, spp=samples)
        output.parent.mkdir(parents=True, exist_ok=True)
        mi.util.write_bitmap(str(output), result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("run", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--times-ms", nargs="+", type=float, default=[0., 55., 100., 164., 216.])
    cli.add_argument("--width", type=int, default=560)
    cli.add_argument("--samples", type=int, default=48)
    cli.add_argument("--camera", choices=["scene", "well", "duck"], default="scene")
    args = cli.parse_args()
    mi.set_variant("scalar_rgb")
    dr.set_thread_count(4)
    for ms in args.times_ms:
        shot(args.run.resolve(), ms/1000, args.output/f"frame_{ms:06.1f}ms.png", args.width, args.samples, args.camera)
