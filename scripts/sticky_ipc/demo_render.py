"""Render real P1 poses with Mitsuba CPU visibility and deterministic studio lighting."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import tempfile

import numpy as np
from PIL import Image

from sphbench.io import fingerprint, read_json, sha256
from sphbench.ir import validate
from sphbench.trajectory import Trajectory


# Pixel extent, orthographic width in mm, yaw and elevation in degrees, vertical target in mm.
CAMERAS = {"impact": ((864, 576), 28., 20., 6., 0.),
           "coast": ((864, 576), 37.5, 20., 6., 0.),
           "strip": ((480, 648), 9.8, 13., 4., 1.06667),
           "bridge": ((864, 504), 5.6, 0., 0., 0.)}


def frames(view):
    return {"impact": range(91), "coast": range(90, 301), "strip": range(51),
            "bridge": range(0, 541, 2)}[view]


@lru_cache(None)
def revision():
    skin = Path(__file__).parents[1]/"group4"/"g4_sponge_render.py"
    return fingerprint([sha256(__file__), sha256(skin)])[:12]


def tile(root, run_id, view, frame):
    return root/revision()/run_id/view/f"{frame:04d}.png"


@lru_cache(12)
def source(run):
    meta, audit = read_json(run/"run_meta.json"), read_json(run/"audit.json")
    case = validate(run/"case_bundle")
    if (meta["case_sha256"] != fingerprint(case) or meta["status"] != "completed" or not audit["passed"]
            or audit["solid_solid_ccd_hits"] != 0 or audit["tet_inversion_failures"] != 0
            or (case["counts"]["liquid_slots"] and (audit["fluid_solid_ccd_hits"] != 0
                                                     or not audit["mass_budget_passed"]))):
        raise ValueError(f"Expected an audited source in {run}")
    tr = Trajectory(run/"standard_trajectory")
    if len(tr.outer) <= 1 or not np.allclose(tr.t[tr.outer], np.arange(len(tr.outer))*case["stages"][0]["dt_s"],
                                           rtol=0, atol=1e-12):
        raise ValueError(f"Nonuniform display clock in {run}")
    return tr, case


def layers(tr, frame, rho, view):
    import drjit as dr
    import mitsuba as mi
    import trimesh
    from scripts.group4.g4_sponge_render import liquid_skin
    mi.set_variant("scalar_rgb")
    dr.set_thread_count(1)
    size, width, yaw, elevation, target = CAMERAS[view]
    xyz = tr.data["x"][tr.outer[frame]]*1e3
    yaw, elevation = np.deg2rad([yaw, elevation])
    origin = [100*np.sin(yaw)*np.cos(elevation), 100*np.sin(elevation), 100*np.cos(yaw)*np.cos(elevation)]
    transform = mi.ScalarTransform4f
    eye = transform.look_at(origin=origin, target=[0., 0., 0.], up=[0., 1., 0.])
    scene = dict(type="scene", integrator=dict(type="aov", aovs="normal:sh_normal,z:depth,mask:albedo"),
                 sensor=dict(type="orthographic", to_world=eye @ transform.scale([width/2, width/2, 1.]),
                             film=dict(type="hdrfilm", width=size[0], height=size[1], rfilter=dict(type="gaussian"))))
    ids, faces = np.unique(tr.data["tri"], return_inverse=True)
    meshes = [trimesh.Trimesh(xyz[ids], faces.reshape(-1, 3), process=False)]
    if tr.nf:
        fluid = xyz[:tr.nf]
        dx = tr.info["dx_m"]*1e3
        # Anchor the reconstruction grid in world space to avoid a moving isosurface lattice.
        bounds = (np.floor(fluid.min(axis=0)/dx-4)*dx, np.ceil(fluid.max(axis=0)/dx+4)*dx)
        skin = liquid_skin(fluid, tr.data["mass"][:tr.nf]/rho*1e9, dx, bounds=bounds, cells_per_dx=3)
        skin.merge_vertices(digits_vertex=5)
        skin.update_faces(skin.nondegenerate_faces(height=1e-6))
        skin.remove_unreferenced_vertices()
        meshes.append(skin)
    with tempfile.TemporaryDirectory() as tmp:
        for i, mesh in enumerate(meshes):
            file = Path(tmp)/f"pose{i}.ply"
            mesh.apply_translation([0., -target, 0.])
            mesh.export(file)
            scene["object"] = dict(type="ply", filename=str(file), face_normals=False,
                                   bsdf=dict(type="diffuse", reflectance=1.))
            buf = np.asarray(mi.render(mi.load_dict(scene), spp=3, seed=19))
            if not np.isfinite(buf).all() or not np.any(buf[:, :, 4] > 0):
                raise ValueError(f"Invalid surface in {view} at frame {frame}")
            yield buf, np.array(origin, dtype=np.float32)/100


def shade(tr, frame, rho, view):
    """Depth-ordered illustration. Blue is translucent for legibility, independent of viscosity."""
    size = CAMERAS[view][0]
    y = np.linspace(0., 1., size[1], dtype=np.float32)[:, None, None]
    rgb = np.broadcast_to(np.array([247, 249, 250], dtype=np.float32)-y*[13, 10, 7],
                          (size[1], size[0], 3)).astype(np.float32)
    depth = np.full(rgb.shape[:2], np.inf, dtype=np.float32)
    for fluid, (buf, eye) in enumerate(layers(tr, frame, rho, view)):
        mask = buf[:, :, 4] > .005
        pixels = buf[mask]
        coverage = pixels[:, 4:5]
        z = pixels[:, 3]/coverage[:, 0]
        n = pixels[:, :3]/coverage
        n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-6)
        def cosine(vec):
            return np.clip(n @ (vec/np.linalg.norm(vec)), 0., 1.)[:, None]
        key = cosine(np.array([-.52, .78, .52], dtype=np.float32))
        rim = cosine(np.array([.8, .44, -.18], dtype=np.float32))
        gloss = cosine(eye+np.array([-.5, .76, .43], dtype=np.float32))
        edge = (1-cosine(eye))**3
        base = rgb[mask]
        if fluid:
            color = [20, 89, 148]+key*[64, 101, 85]+rim**3*[10, 39, 42]
            color += (edge*.45+gloss**75*.85+rim**40*.58)*[213, 218, 220]
            # Show the gel through thin coatings and distinguish free liquid from covered gel.
            alpha = np.where(np.isfinite(depth[mask]), .23, .85)[:, None]+.24*edge+.5*gloss**24
            coverage *= np.minimum(alpha, 1.)*(z[:, None] <= depth[mask, None])
        else:
            color = [177, 69, 23]+key*[76, 99, 48]+rim**3*[56, 49, 33]
            color += (gloss**45*.51+rim**32*.28+edge*.25)*[145, 183, 196]
            depth[mask] = z
        rgb[mask] = base+(np.clip(color, 0, 255)-base)*coverage
    return Image.fromarray(rgb.astype(np.uint8))


def render(job):
    run, view, frame, dest = job
    tr, case = source(run)
    img = shade(tr, frame, case["physics"]["rho0"], view)
    dest.parent.mkdir(parents=True, exist_ok=True)
    img.save(dest, compress_level=2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path)
    parser.add_argument("--views", nargs="+", choices=CAMERAS, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--frames", nargs="+", type=int, help="Optional subset of outer frame numbers")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    jobs = []
    for run in args.runs:
        for view in args.views:
            for i in args.frames or frames(view):
                dest = tile(args.out, run.name, view, i)
                if not dest.is_file():
                    jobs.append((run, view, i, dest))
    print(len(jobs), "frames in", revision(), flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, _ in enumerate(pool.map(render, jobs), start=1):
            if i % 20 == 0 or i == len(jobs):
                print(i, "/", len(jobs), flush=True)
