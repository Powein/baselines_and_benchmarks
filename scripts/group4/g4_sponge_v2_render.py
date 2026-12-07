"""Render V2 accepted states, or the dry-scene bundle at t=0, with Mitsuba 3 and PyMCubes."""
import argparse
import csv
from pathlib import Path
import subprocess
import tempfile

import drjit as dr
import imageio_ffmpeg
import mitsuba as mi
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter, median_filter
import trimesh

from g4_sponge_render import liquid_skin, pigment
from sphbench.io import read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps
from sphbench.trajectory import Trajectory


def filter_matte(rgb, guides):
    """Average display noise only across compatible visible surfaces and depths."""
    shape = np.asarray(guides["shape"]).reshape(rgb.shape[:2])
    depth = np.asarray(guides["depth"]).reshape(rgb.shape[:2])
    normal = np.asarray(guides["normal"])
    guide = median_filter(rgb, size=(3,3,1))
    height, width = shape.shape
    pad = 3
    fields = [np.pad(a, [(pad,pad)]*2+[(0,0)]*(a.ndim-2), mode="edge") for a in (rgb, shape, depth, normal)]
    total, weight = rgb.copy()*.01, np.full(shape.shape, .01, dtype=np.float32)
    for i, j in np.ndindex(2*pad+1, 2*pad+1):
        other, group, z, n = [a[i:i+height, j:j+width] for a in fields]
        w = (group == shape)*np.exp(-((i-pad)**2+(j-pad)**2)/8
                                    -np.sum((normal-n)**2, axis=2)/.075
                                    -((z-depth)/np.maximum(1., depth*.009))**2
                                    -np.sum((guide-other)**2, axis=2)/.085)
        total += other*w[:, :, None]
        weight += w
    return total/weight[:, :, None]


class Source:
    def __init__(self, path):
        self.tr = None
        self.raw = []
        run = path
        if (path/"standard_trajectory/index.json").is_file():
            self.tr = Trajectory(path/"standard_trajectory")
        if (path/"case_bundle").is_dir():
            path = path/"case_bundle"
        self.case = read_json(path/"case.json")
        self.case_hash = sha256(path/"case.json")
        self.data = load_arrays(path, self.case)
        self.t = self.tr.t if self.tr is not None else np.array([0.])
        if self.tr is None and (run/"native_raw").is_dir():
            if self.case["emitters"] or self.case["outflows"]:
                raise ValueError("Live V2 renders require a fixed liquid inventory")
            times, offset = [0.], 0.
            self.raw.append(None)
            n = self.case["counts"]["nodes"]
            for stage in self.case["stages"]:
                job = run/"native_raw"/stage["name"]
                index, coordinates = job/"outer_frames.csv", job/"accepted_x.f64"
                if not index.exists() or not coordinates.exists():
                    break
                complete = 0
                # A writer may be emitting its next row while a live preview starts.
                # Only parse rows with a complete native line ending.
                lines = index.read_bytes().splitlines(keepends=True)
                closed = (line.decode("ascii") for line in lines if line.endswith(b"\n"))
                for row in csv.DictReader(closed):
                    segment, frame = int(row["segment"]), int(row["frame"])
                    time = float(row["time_s"])
                    if coordinates.stat().st_size < segment*n*24:
                        break
                    if frame != complete+1 or not np.isclose(time, frame*stage["dt_s"], atol=1e-12, rtol=0):
                        raise ValueError("Native outer frame disagrees with the V2 clock")
                    times.append(offset+time)
                    self.raw.append((coordinates, segment-1))
                    complete = frame
                if complete != stage_steps(stage):
                    break
                offset += stage["duration_s"]
            self.t = np.array(times)
        self.faces = self.data["surface"]
        self.owner = self.data["body_id"][self.faces[:, 0]]

    def frame(self, ms):
        target = ms*.001
        if target < self.t[0]-1e-12 or target > self.t[-1]+1e-12:
            raise ValueError(f"No recorded state at {ms} ms")
        i = int(np.abs(self.t-target).argmin())
        if self.tr is None:
            x = self.data["x_initial"]
            if self.raw and i:
                path, segment = self.raw[i]
                n = self.case["counts"]["nodes"]
                x = np.fromfile(path, "<f8", count=n*3, offset=segment*n*24).reshape(n, 3)
            return x*1000, np.arange(self.case["counts"]["liquid_slots"]), self.t[i]
        f = self.tr.frame(i)
        return f.x*1000, np.flatnonzero(f.active_fluid), f.t_s


def foam_finish(mesh, reference, rgb, folder):
    # Material coordinates keep the fine matte grain attached to the moving struts.
    # All displayed macroscopic pore openings come from the original P1 boundary.
    tri = reference[mesh.faces]
    normal = np.cross(tri[:,1]-tri[:,0], tri[:,2]-tri[:,0])
    axis = np.abs(normal).argmax(axis=1)
    keys = np.column_stack((mesh.faces.ravel(), np.repeat(axis, 3)))
    pairs, local = np.unique(keys, axis=0, return_inverse=True)
    nodes, projection = pairs.T
    uv = np.empty((len(nodes),2))
    for i, plane in enumerate(((1,2), (0,2), (0,1))):
        mask = projection == i
        uv[mask] = reference[nodes[mask]][:,plane]/7.5
    mesh = trimesh.Trimesh(mesh.vertices[nodes], local.reshape(-1,3), vertex_normals=mesh.vertex_normals[nodes],
                           visual=trimesh.visual.texture.TextureVisuals(uv=uv), process=False)
    grain = np.random.default_rng(6405).normal(size=(128,128))
    fine = gaussian_filter(grain, 1.4, mode="wrap")
    coarse = gaussian_filter(grain, 4.5, mode="wrap")
    fine = (fine-fine.mean())/fine.std()
    coarse = (coarse-coarse.mean())/coarse.std()
    tone = np.clip(.91+.055*fine+.035*coarse, .67, 1.)
    relief = np.clip(.5+.12*fine+.055*coarse, 0., 1.)
    def bitmap(name, values):
        path = Path(folder)/(name+".exr")
        mi.Bitmap(np.asarray(values,dtype=np.float32)).write(str(path))
        return dict(type="bitmap", filename=str(path), raw=True, wrap_mode="repeat")
    color = bitmap("foam_color", tone[:,:,None]*np.asarray(rgb))
    bump = bitmap("foam_height", relief)
    return mesh, dict(type="bumpmap", texture=bump, scale=.038,
                      material=dict(type="diffuse", reflectance=color))


def linear_color(hex_color):
    code = hex_color.lstrip("#")
    srgb = np.array([int(code[k:k+2], 16)/255. for k in (0, 2, 4)])
    return np.where(srgb <= .04045, srgb/12.92, ((srgb+.055)/1.055)**2.4)


def duck_print(mesh, reference, eye_triangles, skin_rgb, eye_rgb, path):
    # The two coarse eye patches locate the printed markings in the rest material.
    # Match their combined projected area on the true deforming P1 boundary.
    centers = eye_triangles.mean(axis=1)
    horizontal = centers[:, (0, 2)]
    _, _, axes = np.linalg.svd(horizontal-horizontal.mean(axis=0), full_matrices=False)
    across = np.array([axes[0, 0], 0., axes[0, 1]])
    along = np.cross(across, [0., 1., 0.])
    normal = np.cross(eye_triangles[:, 1]-eye_triangles[:, 0], eye_triangles[:, 2]-eye_triangles[:, 0])
    area = .5*np.abs(normal@across)
    origin = np.average(centers, weights=area, axis=0)
    radius = np.sqrt(area.sum()/(2*np.pi))
    uv = .5 + np.column_stack(((reference-origin)@along, reference[:, 1]-origin[1]))/(4*radius)
    mesh.visual = trimesh.visual.texture.TextureVisuals(uv=uv)
    axis = (np.arange(128)+.5)/128-.5
    distance = np.hypot(axis[:, None], axis[None, :])
    ink = np.clip((.254-distance)/.008, 0., 1.)[:, :, None]
    color = (1.-ink)*skin_rgb + ink*eye_rgb
    mi.Bitmap(color.astype(np.float32)).write(str(path))
    return dict(type="bitmap", filename=str(path), raw=True, wrap_mode="clamp")


def render(source, ms, path, camera, width, spp, denoiser):
    xyz, ids, time = source.frame(ms)
    transform = mi.ScalarTransform4f
    eye, focus, fov = {"scene": ([13., 87., 238.], [0., 47., 0.], 31.5),
                       "oblique": ([26., 115., 235.], [0., 46., 0.], 31.5),
                       "foam": ([16., 79., 124.], [0., 66., 0.], 31.),
                       "screen": ([25., 31., 125.], [0., 57., 0.], 31.),
                       "pool": ([5., 39., 98.], [0., 5.5, 0.], 34.)}[camera]
    height = width if camera in ("scene","oblique") else 2*round(.34*width)
    scene = dict(type="scene", integrator=dict(type="path", max_depth=32, rr_depth=14),
                 sensor=dict(type="perspective", to_world=transform.look_at(origin=eye, target=focus, up=[0,1,0]),
                             fov=fov, fov_axis="x", sampler=dict(type="independent", sample_count=spp),
                             film=dict(type="hdrfilm", width=width, height=height, rfilter=dict(type="gaussian"))),
                 environment=dict(type="constant", radiance=dict(type="rgb", value=[.32, .39, .46])))

    def softbox(name, loc, target, size, intensity):
        pose = transform.look_at(origin=loc, target=target, up=[0,1,0]) @ transform.scale([*size, 1.])
        scene[name] = dict(type="rectangle", to_world=pose, emitter=dict(type="area",
                           radiance=dict(type="rgb", value=intensity)))

    softbox("key", [-68, 109, 85], [0, 45, -4], [29, 38], [8.0, 7.5, 6.9])
    softbox("fill", [74, 54, 92], [0, 37, -8], [16, 41], [4.0, 4.6, 5.0])
    softbox("window_strip", [-56, 82, 112], [-36, 80, 46], [1.3, 14.], [5.0, 5.3, 5.5])
    # Sample the studio illumination just inside the observation window. A shadow
    # ray from the interior to an exterior softbox crosses the dielectric sheet.
    for i, (p, value) in enumerate((([-32,84,41], [3100.,2950.,2690.]),
                                    ([32,62,42], [2200.,2410.,2570.]),
                                    ([-21,34,43], [1850.,1860.,1780.]),
                                    ([21,17,43], [980.,1060.,1140.]))):
        scene[f"window_fill_{i}"] = dict(type="point", position=p, intensity=dict(type="rgb", value=np.array(value)*.48))
    scene["ground"] = dict(type="rectangle", to_world=transform.translate([0,-.35,0])
                           @ transform.rotate([1,0,0], -90) @ transform.scale([2000,2000,1]),
                           bsdf=dict(type="diffuse", reflectance=dict(type="rgb", value=[.36,.42,.45])))
    vis, coat = source.case["visualization"], source.data["surface_material"]
    with tempfile.TemporaryDirectory() as temp:
        def add(name, mesh, bsdf, smooth=False, emission=None):
            file = Path(temp)/(name+".ply")
            file.write_bytes(trimesh.exchange.ply.export_ply(mesh, vertex_normal=smooth))
            scene[name] = dict(type="ply", filename=str(file), face_normals=not smooth, bsdf=bsdf)
            if emission is not None:
                scene[name]["emitter"] = dict(type="area", radiance=dict(type="rgb", value=emission))

        for g in source.case["groups"]:
            name = g["name"]
            mask = source.owner == g["id"]
            if not mask.any():
                continue
            surface = source.faces[mask]
            full = trimesh.Trimesh(xyz, surface, process=False)
            for c in np.unique(coat[mask]):
                if name.startswith("duck") and c == 5:
                    continue
                faces = source.faces[mask & (coat == c)]
                if name.startswith("duck") and c == 3:
                    faces = source.faces[mask & np.isin(coat, [3, 5])]
                if name == "chamber":
                    # Use the real rear wall as a studio diffuser. The vertical
                    # ceramic pool liner has a slightly cooler white than the apron.
                    q = xyz[faces]
                    back = (np.abs(q[:, :, 2]+46.) < 1e-6).all(axis=1)
                    liner = (q[:, :, 1].max(axis=1) < 5.51) & (np.ptp(q[:, :, 1], axis=1) > 5.)
                    for part, tag, rgb, glow in ((back, "rear", [.83,.85,.86], [.43,.49,.54]),
                                                (liner, "liner", [.67,.77,.80], None)):
                        if part.any():
                            ids_part, local = np.unique(faces[part], return_inverse=True)
                            panel = trimesh.Trimesh(xyz[ids_part], local.reshape(-1,3), process=False)
                            finish = dict(type="twosided", material=dict(type="diffuse",
                                          reflectance=dict(type="rgb", value=rgb)))
                            add(f"chamber_{tag}_{c}", panel, finish, emission=glow)
                    faces = faces[~(back | liner)]
                    if not len(faces):
                        continue
                nodes, local = np.unique(faces, return_inverse=True)
                mesh = trimesh.Trimesh(xyz[nodes], local.reshape(-1,3), vertex_normals=full.vertex_normals[nodes],
                                       process=False)
                rgb = linear_color(vis["coating_colors"].get(str(c), vis["body_colors"][name])).tolist()
                bsdf = pigment(rgb, .14 if name.startswith("duck") else .48)
                if name.startswith("duck"):
                    bsdf["specular_reflectance"] = dict(type="rgb", value=[.62,.62,.62])
                    if c == 3:
                        eye = source.faces[mask & (coat == 5)]
                        bsdf["diffuse_reflectance"] = duck_print(
                            mesh, source.data["x_ref"][nodes], source.data["x_ref"][eye], np.asarray(rgb),
                            linear_color(vis["coating_colors"]["5"]), Path(temp)/(name+"_print.exr"))
                if name == "sponge":
                    mesh, bsdf = foam_finish(mesh, source.data["x_ref"][nodes]*1000., rgb, temp)
                if name == "glass_front":
                    bsdf = dict(type="blendbsdf", weight=.52, bsdf_0=dict(type="null"),
                                bsdf_1=dict(type="thindielectric", int_ior=1.52))
                    # The optical bevel lies on the exterior side of the exact contact pane.
                    # Its outline follows the four observed corners in the current state.
                    lo, hi = mesh.bounds
                    outline = np.array([[lo[0],lo[1],hi[2]], [hi[0],lo[1],hi[2]],
                                        [hi[0],hi[1],hi[2]], [lo[0],hi[1],hi[2]]])
                    front = outline.copy()
                    front[:, :2] += .38*np.sign(outline.mean(axis=0)[:2]-front[:, :2])
                    front[:, 2] += .68
                    bevel_faces = []
                    for i in range(4):
                        j = (i+1) % 4
                        bevel_faces.extend([[i,j,j+4], [i,j+4,i+4]])
                    bevel = trimesh.Trimesh(np.vstack((outline, front)), bevel_faces, process=False)
                    polish = dict(type="roughdielectric", int_ior=1.52, alpha=.045,
                                  specular_transmittance=dict(type="rgb", value=[.53,.82,.81]))
                    add(f"{name}_bevel_{c}", bevel, polish)
                if name == "chamber":
                    bsdf = dict(type="twosided", material=dict(type="diffuse",
                                reflectance=dict(type="srgb", color=rgb)))
                if name == "wire_screen":
                    bsdf = dict(type="roughconductor", eta=dict(type="rgb", value=[2.9,2.9,2.9]),
                                k=dict(type="rgb", value=[3.0,3.0,3.0]), alpha=.32)
                add(f"{name}_{c}", mesh, bsdf, name.startswith("duck") or name in ("wire_screen", "sponge"))
        if len(ids):
            dx = source.case["physics"]["diameter"]*1000
            pos = xyz[ids]
            volume = source.data["mass"][ids]*1e9/source.case["physics"]["rho0"]
            water = liquid_skin(pos, volume, dx, bounds=(pos.min(axis=0)-3*dx, pos.max(axis=0)+3*dx),
                                cells_per_dx=2.5)
            add("water", water, dict(type="roughdielectric", int_ior=1.333, alpha=.016,
                                     specular_transmittance=dict(type="rgb", value=[.86,.965,.995])), True)
        loaded = mi.load_dict(scene)
        # Independent batches suppress isolated high-energy paths from the many
        # water interfaces. This combines samples of the very same accepted state.
        batches = min(5, max(1, spp//12))
        sizes = np.full(batches, spp//batches)
        sizes[:spp % batches] += 1
        radiance = [np.asarray(mi.render(loaded, seed=31+i, spp=int(size)))[:, :, :3].copy()
                    for i, size in enumerate(sizes)]
        pixels = np.median(radiance, axis=0) if batches > 2 else np.mean(radiance, axis=0)
        if denoiser:
            # The glass stays in the optical path. Use the visible solids and
            # liquid behind it for the denoiser's discontinuity guides.
            guide_scene = {k:v for k,v in scene.items() if not k.startswith("glass_front_")}
            guide_scene["integrator"] = dict(type="aov", aovs="albedo:albedo,normal:sh_normal,shape:shape_index,depth:depth")
            guided = mi.load_dict(guide_scene)
            mi.render(guided, seed=31, spp=1)
            guides = dict(guided.sensors()[0].film().bitmap().split())
            raw, clean = Path(temp)/"raw.pfm", Path(temp)/"clean.pfm"
            mi.Bitmap(np.clip(pixels, 0., 8.)).write(str(raw))
            albedo, normal = Path(temp)/"albedo.pfm", Path(temp)/"normal.pfm"
            mi.Bitmap(np.asarray(guides["albedo"])[:, :, :3].copy()).write(str(albedo))
            mi.Bitmap(np.asarray(guides["normal"])[:, :, :3].copy()).write(str(normal))
            subprocess.run([str(denoiser), "-d", "cpu", "--hdr", str(raw), "--alb", str(albedo), "--nrm", str(normal),
                            "--input_scale", "1", "--threads", "4", "-o", str(clean)], check=True,
                           stdout=subprocess.DEVNULL)
            pixels = np.asarray(mi.Bitmap(str(clean)))
        display = 1.-np.exp(-1.2*np.maximum(pixels, 0.))
        if denoiser:
            display = filter_matte(display, guides)
        mi.util.write_bitmap(str(path), display, write_async=False)
    return time


def recorded_ms(sources, ms):
    if len(sources) > 1:
        # Bisection endpoints may differ between arms. The recorded outer clock is shared.
        clocks = [src.t[src.tr.outer] if src.tr is not None else src.t for src in sources]
        clock = np.intersect1d(np.round(clocks[0], 12), np.round(clocks[1], 12))
    else:
        clock = sources[0].t
    if not len(clock) or ms < clock[0]*1000-1e-9 or ms > clock[-1]*1000+1e-9:
        raise ValueError(f"No recorded clock covering {ms} ms")
    return float(clock[np.abs(clock-ms*.001).argmin()]*1000.)


def strip(sources, ms, folder, camera, width, samples, denoiser):
    labels, panels = [], []
    for src in sources:
        label = src.case["arm_id"]
        sub = folder/label
        sub.mkdir(parents=True, exist_ok=True)
        path = sub/f"{camera}_{ms:08.3f}ms.png"
        actual = render(src, ms, path, camera, width, samples, denoiser)
        material = (f"{src.case['physics']['surface_tension']:.3f} N/m"
                    if src.case["counts"]["liquid_slots"] else "Dry compression")
        labels.append(f"{material}    {actual*1000:.2f} ms")
        with Image.open(path) as img:
            panels.append(img.convert("RGB"))
    height = panels[0].height
    combined = Image.new("RGB", (width*len(panels), height+32), "#f7f7f3")
    draw = ImageDraw.Draw(combined)
    for i, (panel, label) in enumerate(zip(panels, labels)):
        combined.paste(panel, (i*width, 0))
        draw.text((i*width+10, height+6), label, font=ImageFont.load_default(size=16), fill="#243038")
    return combined


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--control", type=Path)
    cli.add_argument("--times-ms", type=float, nargs="+")
    cli.add_argument("--camera", choices=("scene", "oblique", "pool", "screen", "foam"), default="scene")
    cli.add_argument("--width", type=int, default=640)
    cli.add_argument("--samples", type=int, default=32)
    cli.add_argument("--threads", type=int, default=5, help="CPU rendering workers")
    cli.add_argument("--oidn", type=Path, help="optional CPU oidnDenoise executable for display rendering")
    cli.add_argument("--video-frames", type=int, default=0, help="sample this many physical times for a 24 fps MP4")
    args = cli.parse_args()
    if args.width < 2 or args.samples < 1 or args.threads < 1 or args.video_frames < 0:
        cli.error("Render dimensions and sampling must be positive")
    if args.video_frames and args.width % 2:
        cli.error("MP4 output requires an even panel width")
    mi.set_variant("scalar_rgb")
    dr.set_thread_count(args.threads)
    src = [Source(p.resolve()) for p in [args.source, args.control] if p is not None]
    args.out.mkdir(parents=True, exist_ok=True)
    times = args.times_ms
    if times is None:
        times = [t*1000 for t in src[0].case["visualization"]["keyframe_times_s"] if t <= min(s.t[-1] for s in src)+1e-12]
    clocks = [recorded_ms(src, ms) for ms in times]
    provenance = dict(camera=args.camera, width=args.width, samples_per_pixel=args.samples, render_threads=args.threads,
                      case_sha256={s.case["arm_id"]: s.case_hash for s in src},
                      renderer_sha256=sha256(Path(__file__)),
                      liquid_skin_sha256=sha256(Path(__file__).with_name("g4_sponge_render.py")),
                      denoiser_sha256=sha256(args.oidn) if args.oidn else None)
    panels = [strip(src, ms, args.out, args.camera, args.width, args.samples, args.oidn) for ms in clocks]
    if panels:
        sheet = Image.new("RGB", (panels[0].width, panels[0].height*len(panels)))
        for j, panel in enumerate(panels):
            sheet.paste(panel, (0, j*panel.height))
        target = args.out/(args.camera+"_keyframes.png")
        sheet.save(target)
        records = []
        for requested, actual in zip(times, clocks):
            files = [Path(s.case["arm_id"])/f"{args.camera}_{actual:08.3f}ms.png" for s in src]
            records.append(dict(requested_ms=requested, recorded_ms=actual,
                                panels={p.as_posix(): sha256(args.out/p) for p in files}))
        save_json(target.with_suffix(".json"), dict(**provenance, frames=records, sheet_sha256=sha256(target)))
    if args.video_frames:
        frames = [recorded_ms(src, ms) for ms in np.linspace(0., min(s.t[-1] for s in src)*1000, args.video_frames)]
        model = dict(**provenance, fps=24, times_ms=frames)
        target = args.out/(args.camera+".mp4")
        with tempfile.TemporaryDirectory(dir=args.out) as tmp:
            video = Path(tmp)/target.name
            writer = None
            try:
                for ms in frames:
                    panel = strip(src, ms, args.out/"video_frames", args.camera, args.width, args.samples, args.oidn)
                    if writer is None:
                        writer = imageio_ffmpeg.write_frames(str(video), panel.size, fps=24,
                                                             codec="libx264", macro_block_size=1)
                        writer.send(None)
                    writer.send(np.asarray(panel).tobytes())
            finally:
                if writer is not None:
                    writer.close()
            model["video_sha256"] = sha256(video)
            video.replace(target)
            save_json(args.out/(args.camera+"_video.json"), model)
