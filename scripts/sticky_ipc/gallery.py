"""Oblique, same-scale-per-column stills with the optional Group 4 CPU renderer."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import drjit as dr
import mitsuba as mi
import numpy as np
from PIL import Image, ImageDraw
import trimesh

from scripts.group4.g4_sponge_render import liquid_skin, pigment
from scripts.sticky_ipc.rebound import Paths, index, load, select
from scripts.sticky_ipc.rebound_views import font, INK, GRAY
from sphbench.io import fingerprint, read_json, sha256


def shot(tr, i, rho, size, width_mm, samples, denoiser=None):
    xyz = tr.data["x"][tr.outer[i]]*1e3
    transform = mi.ScalarTransform4f
    def aim(pos):
        return transform.look_at(origin=pos, target=[0., 0., 0.], up=[0., 1., 0.])
    camera = aim([48., 19., 100.]) @ transform.scale([width_mm/2]*2+[1.])
    scene = dict(type="scene", integrator=dict(type="path", max_depth=12, rr_depth=6),
                 sensor=dict(type="orthographic", to_world=camera,
                             film=dict(type="hdrfilm", width=size[0], height=size[1],
                                       rfilter=dict(type="gaussian"))),
                 sky=dict(type="constant", radiance=dict(type="rgb", value=[.37, .42, .47])))
    for name, position, dims, light in (("key", [-26, 40, 44], [22, 15, 1], [6., 5.9, 5.8]),
                                        ("rim", [36, 24, -30], [18, 5, 1], [7.1, 8.4, 9.])):
        scene[name] = dict(type="rectangle", to_world=aim(position) @ transform.scale(dims),
                           emitter=dict(type="area", radiance=dict(type="rgb", value=light)))
    scene["back"] = dict(type="rectangle", to_world=aim([-32., -13., -67.]) @ transform.scale([160, 160, 1]),
                         bsdf=dict(type="diffuse", reflectance=dict(type="rgb", value=[.71, .76, .81])))
    with tempfile.TemporaryDirectory() as tmp:
        def add(name, mesh, bsdf):
            file = Path(tmp)/(name+".ply")
            mesh.export(file)
            scene[name] = dict(type="ply", filename=str(file), face_normals=False, bsdf=bsdf)
        ids, tri = np.unique(tr.data["tri"], return_inverse=True)
        add("gel", trimesh.Trimesh(xyz[ids], tri.reshape(-1, 3), process=False), pigment([.96, .49, .10], .28))
        if tr.nf:
            fluid = xyz[:tr.nf]
            bounds = (fluid.min(axis=0)-1., fluid.max(axis=0)+1.)
            surface = liquid_skin(fluid, tr.data["mass"][:tr.nf]/rho*1e9, tr.info["dx_m"]*1e3,
                                  bounds=bounds, cells_per_dx=3)
            # Weld coincident marching-cubes corners before PLY normal interpolation.
            surface.merge_vertices(digits_vertex=5)
            surface.update_faces(surface.nondegenerate_faces(height=1e-6))
            surface.remove_unreferenced_vertices()
            add("liquid", surface, dict(type="dielectric", int_ior=1.333,
                specular_transmittance=dict(type="rgb", value=[.74, .91, .99])))
        image = mi.load_dict(scene)
        pixels = np.asarray(mi.render(image, seed=19, spp=samples))
        if not np.isfinite(pixels).all():
            raise ValueError("Nonfinite radiance in soft-ball rendering")
        rgb = mi.Bitmap(np.clip(pixels, 0., 8.))
        if denoiser:
            raw, clean = Path(tmp)/"raw.pfm", Path(tmp)/"clean.pfm"
            rgb.write(str(raw))
            subprocess.run([str(denoiser), "-d", "cpu", "--hdr", str(raw), "--threads", "2",
                            "--input_scale", "1", "-o", str(clean)], check=True, stdout=subprocess.DEVNULL)
            rgb = mi.Bitmap(str(clean))
        return Image.fromarray(np.array(rgb.convert(
            mi.Bitmap.PixelFormat.RGB, mi.Struct.Type.UInt8, srgb_gamma=True)))


def gallery(runs, out, samples, denoiser, cache=None, validation=None):
    paths = Paths()
    sources = [load(r, paths) for r in runs]
    if validation:
        manifest = read_json(validation)
        native = {t.arm: t for t in sources if t.eps is None}
        best, = [t for t in sources if t.info["run_id"] == manifest["selected_run_id"]]
        if (len(native) != 4 or best.eps is None or any(t.info not in manifest["sources"] for t in sources)):
            raise ValueError("Expected the validated native arms and selected Sticky run")
    else:
        native, _, best = select(sources)
    tracks = [best, native["no_wetting"], native["thin_liquid"], native["thick_liquid"]]
    labels = [("Sticky IPC", f"Normal  εc = {best.eps:g}"), ("Thin film  90°", "0.01 Pa·s"),
              ("Thin film  30°", "0.01 Pa·s"), ("Viscous film  30°", "1.00 Pa·s")]
    # All methods share the camera and scale within each column.
    columns = [(10, 336, 20), (30, 576, 35), (60, 920, 68)]
    out.mkdir(parents=True, exist_ok=True)
    if cache:
        cache.mkdir(parents=True, exist_ok=True)
    canvas = Image.new("RGB", (260+sum(w+6 for _, w, _ in columns), 60+4*320), "white")
    draw = ImageDraw.Draw(canvas)
    left = 260
    for ms, w, _ in columns:
        draw.text((left+w/2, 30), f"{ms} ms", font=font(24, True), fill=INK, anchor="mm")
        left += w+6
    for row, ((title, detail), track) in enumerate(zip(labels, tracks)):
        rho = read_json(track.tr.path.parent/"case_bundle/case.json")["physics"]["rho0"]
        top = 60+320*row
        draw.text((12, top+136), title, font=font(22, True), fill=INK, anchor="lm")
        draw.text((12, top+173), detail, font=font(20), fill=GRAY, anchor="lm")
        left = 260
        for ms, w, scale in columns:
            print(track.arm, ms, flush=True)
            key = fingerprint([track.info, ms, samples, str(denoiser), sha256(__file__)])
            file = cache/(key+".png") if cache else None
            if file and file.is_file():
                tile = Image.open(file)
            else:
                tile = shot(track.tr, index(track.values[:, 0], ms*.001), rho, (w, 314), scale, samples, denoiser)
                if file:
                    tile.save(file)
            canvas.paste(tile, (left, top))
            left += w+6
    canvas.save(out/"oblique.png")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runs", type=Path, nargs="+")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--samples", type=int, default=48)
    p.add_argument("--oidn", type=Path)
    p.add_argument("--cache", type=Path, help="Optional tile cache for repeated comparisons of archived runs")
    p.add_argument("--validation", type=Path, help="Select by run ID in calibrate.py validation.json")
    args = p.parse_args()
    mi.set_variant("scalar_rgb")
    dr.set_thread_count(2)
    gallery(args.runs, args.out, args.samples, args.oidn, args.cache, args.validation)
