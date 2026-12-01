import gzip
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from importlib.metadata import version
from pathlib import Path

import numpy as np
import trimesh
from scipy.spatial.transform import Rotation

from ..io import fingerprint, identifier, read_json, save_json, sha256
from .geometry import elevate, exterior, positive, quality


class Registry:
    def __init__(self, paths):
        self.root = paths.assets
        self.entries = read_json(paths.root / "assets/manifest.json")["assets"]

    def raw(self, name):
        return self.root / "raw" / identifier(name) / self.entries[name]["file"]

    def fetch(self, name):
        entry, target = self.entries[name], self.raw(name)
        if target.exists():
            if sha256(target) != entry["sha256"]:
                raise ValueError(f"Raw asset hash mismatch: {target}")
            return target
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=target.parent) as temp:
            archive, unpacked = Path(temp) / "download", Path(temp) / "surface"
            with urllib.request.urlopen(entry["url"], timeout=90) as src, archive.open("wb") as dst:
                shutil.copyfileobj(src, dst)
            if sha256(archive) != entry["archive_sha256"]:
                raise ValueError(f"Download hash mismatch: {name}")
            if "member" in entry:
                with tarfile.open(archive, "r:gz") as tar:
                    member = tar.getmember(entry["member"])
                    if not member.isfile():
                        raise ValueError("Expected a regular surface file in archive")
                    with tar.extractfile(member) as src, unpacked.open("wb") as dst:
                        shutil.copyfileobj(src, dst)
            elif entry["url"].split("?")[0].endswith(".gz"):
                with gzip.open(archive, "rb") as src, unpacked.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
            else:
                archive.rename(unpacked)
            if sha256(unpacked) != entry["sha256"]:
                raise ValueError(f"Extracted surface hash mismatch: {name}")
            unpacked.replace(target)
        return target

    def location(self, name, variant):
        entry = self.entries[name]
        key = fingerprint([4, entry["sha256"], entry["normalize"], entry["variants"][variant]])
        return self.root / "processed" / identifier(name) / identifier(variant) / key[:20]

    def verify(self, name, variant):
        target = self.location(name, variant)
        meta = read_json(target / "build_meta.json")
        entry = self.entries[name]
        if (meta["asset"] != name or meta["variant"] != variant or meta["parameters"] != entry["variants"][variant] or
                meta["normalize"] != entry["normalize"] or meta["raw_sha256"] != entry["sha256"] or
                sha256(self.raw(name)) != meta["raw_sha256"] or
                meta["mesh_sha256"] != sha256(target / "mesh.npz")):
            raise ValueError(f"Asset verification failed: {target}")
        return target

    def prepare(self, name, variant):
        raw = self.fetch(name)
        target = self.location(name, variant)
        if target.exists():
            return self.verify(name, variant)
        entry = self.entries[name]
        params = entry["variants"][variant]
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=target.parent) as temp:
            build = Path(temp) / "build"
            build.mkdir()
            mesh = build / "mesh.npz"
            recipe = Path(temp) / "recipe.json"
            save_json(recipe, dict(raw=str(raw), normalize=entry["normalize"], params=params, output=str(mesh)))
            # TetGen can write diagnostics in its current directory or terminate on bad input.
            env = os.environ.copy()
            env["PYTHONPATH"] = os.pathsep.join(str(Path(p).resolve()) for p in sys.path if p)
            proc = subprocess.run([sys.executable, "-m", "sphbench.assets.registry", str(recipe)],
                                  cwd=temp, env=env, capture_output=True)
            if proc.returncode:
                raise ValueError(f"Meshing {name}/{variant} failed ({proc.returncode}): " +
                                 proc.stderr.decode("utf-8", errors="replace")[-1600:])
            report = read_json(Path(temp) / "quality.json")
            (build / ".gitignore").write_text("*\n", encoding="ascii")
            save_json(build / "build_meta.json", dict(asset=name, variant=variant, units="SI",
                      raw_sha256=entry["sha256"], mesh_sha256=sha256(mesh), parameters=params,
                      normalize=entry["normalize"], quality=report,
                      tools={k: version(k) for k in ("trimesh", "pymeshfix", "tetgen", "fast-simplification", "pymeshlab")}))
            try:
                build.rename(target)
            except OSError:
                if not target.is_dir():
                    raise
        return self.verify(name, variant)


def prepare_mesh(path, normalize, params):
    import fast_simplification
    import pymeshfix
    import pymeshlab
    import tetgen

    if Path(path).suffix.lower() == ".msh":
        import meshio
        source = meshio.read(path)
        mesh = trimesh.Trimesh(source.points, source.get_cells_type("triangle"), process=True)
    else:
        mesh = trimesh.load_mesh(path, process=True)
    if not isinstance(mesh, trimesh.Trimesh) or not len(mesh.faces):
        raise ValueError("Expected one triangular surface mesh")
    mesh.update_faces(mesh.unique_faces() & mesh.nondegenerate_faces())
    mesh.remove_unreferenced_vertices()
    x, faces = mesh.vertices, mesh.faces
    if len(faces) > params["surface_faces"]:
        x, faces = fast_simplification.simplify(x, faces, target_count=params["surface_faces"])
    # Repair in source units; all later dimensional gates are in SI.
    x, faces = pymeshfix.clean_from_arrays(np.asarray(x), np.asarray(faces, dtype=np.int32))
    mesh = trimesh.Trimesh(x, faces, process=True)
    remesher = pymeshlab.MeshSet()
    remesher.add_mesh(pymeshlab.Mesh(mesh.vertices, mesh.faces))
    if "surface_voxel_m" in params:
        rotation = Rotation.from_euler("xyz", normalize["rotate_xyz_deg"], degrees=True)
        source_height = np.ptp(rotation.apply(mesh.vertices)[:, 1])
        voxel = params["surface_voxel_m"] * source_height / normalize["height_m"]
        remesher.generate_resampled_uniform_mesh(cellsize=pymeshlab.PureValue(voxel), offset=pymeshlab.PureValue(0),
                                                 multisample=True, mergeclosevert=True)
        remesher.apply_coord_taubin_smoothing(stepsmoothnum=6)
    # Mean edge length of equilateral faces covering the repaired surface.
    edge = np.sqrt(4 * mesh.area / (np.sqrt(3) * params["surface_faces"]))
    remesher.meshing_isotropic_explicit_remeshing(iterations=8, targetlen=pymeshlab.PureValue(edge), featuredeg=65)
    remesh = remesher.current_mesh()
    # Reprojection in thin regions can bring previously disjoint faces into contact.
    x, faces = pymeshfix.clean_from_arrays(remesh.vertex_matrix(), remesh.face_matrix())
    mesh = trimesh.Trimesh(x, faces, process=True)
    mesh.fix_normals()
    if not mesh.is_volume or len(mesh.split(only_watertight=False)) != 1:
        raise ValueError("Surface repair did not yield a closed, oriented, single solid")
    x = Rotation.from_euler("xyz", normalize["rotate_xyz_deg"], degrees=True).apply(mesh.vertices)
    height = float(normalize["height_m"])
    if normalize["anchor"] != "bottom_center" or not height > 0 or np.ptp(x[:, 1]) <= 0:
        raise ValueError("Invalid bottom-centered Y-up normalization")
    x /= np.ptp(x[:, 1])
    origin = (x.min(axis=0) + x.max(axis=0)) * 0.5
    origin[1] = x[:, 1].min()
    generator = tetgen.TetGen(x - origin, np.asarray(mesh.faces, dtype=np.int32))
    nodes, cells, *_ = generator.tetrahedralize(
        order=1, quality=True, minratio=params["radius_edge_ratio"], fixedvolume=True,
        maxvolume=params["max_volume_m3"] / height**3, quiet=True)
    nodes = nodes * height
    cells = positive(nodes, cells)
    gate = dict(min_altitude_m=params["min_altitude_m"], min_mean_ratio=params.get("min_mean_ratio", .04))
    quality(nodes, cells, **gate)
    macro = np.empty((0, 10), dtype="<i8")
    if params["element"] == "p2p0":
        nodes, cells, macro = elevate(nodes, cells)
    elif params["element"] != "p1":
        raise ValueError("Unknown element")
    return nodes, cells, macro, quality(nodes, cells, **gate)


if __name__ == "__main__":
    recipe = read_json(sys.argv[1])
    x, cells, macro, report = prepare_mesh(recipe["raw"], recipe["normalize"], recipe["params"])
    np.savez(recipe["output"], x=x, tets=cells, tet10=macro, tri=exterior(cells))
    save_json(Path("quality.json"), report)
