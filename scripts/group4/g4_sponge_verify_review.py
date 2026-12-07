"""Reopen the full sponge review sequence and compare geometry and fields to the accepted trajectory."""
import argparse
import hashlib
from pathlib import Path

import meshio
import numpy as np

from sphbench.assets.geometry import volumes
from sphbench.io import read_json, save_json, sha256
from sphbench.trajectory import Trajectory


def check_particles(path, frame, count):
    properties = ["x", "y", "z", "vx", "vy", "vz", "speed", "rho"]
    expected = ["ply", "format binary_little_endian 1.0", f"element vertex {count}",
                *(f"property double {key}" for key in properties), "property int particle_id", "end_header"]
    with path.open("rb") as stream:
        if [stream.readline().decode("ascii").strip() for _ in expected] != expected:
            raise ValueError(f"Unexpected particle fields in {path}")
        dtype = [("x", "<f8", 3), ("v", "<f8", 3), ("speed", "<f8"), ("rho", "<f8"), ("id", "<i4")]
        particles = np.fromfile(stream, dtype=dtype)
    np.testing.assert_array_equal(particles["id"], np.arange(count))
    np.testing.assert_array_equal(particles["x"], frame.x[:count])
    np.testing.assert_array_equal(particles["v"], frame.v[:count])
    np.testing.assert_array_equal(particles["speed"], np.linalg.norm(frame.v[:count], axis=1))
    np.testing.assert_array_equal(particles["rho"], frame.rho[:count])


def check_surface(path, expected_x, expected_faces, expected_patches, patch_sizes):
    with path.open(encoding="ascii") as stream:
        lines = stream.read().splitlines()
    if lines[0] != "mtllib coatings.mtl":
        raise ValueError(f"OBJ has no coating material library in {path}")
    groups = [line[2:] for line in lines if line.startswith("g ")]
    materials = [line[7:] for line in lines if line.startswith("usemtl ")]
    if groups != expected_patches or materials != expected_patches:
        raise ValueError(f"Unexpected surface groups or materials in {path}")
    boundaries = [i for i, line in enumerate(lines) if line.startswith("g ")] + [len(lines)]
    sizes = [sum(line.startswith("f ") for line in lines[start:stop]) for start, stop in zip(boundaries, boundaries[1:])]
    if sizes != patch_sizes:
        raise ValueError(f"Surface faces assigned to the wrong material in {path}")
    np.testing.assert_array_equal(np.array([line[2:].split() for line in lines if line.startswith("v ")], float), expected_x)
    np.testing.assert_array_equal(np.array([line[2:].split() for line in lines if line.startswith("f ")], int), expected_faces)


def prefix_hash(path, length):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while length:
            block = stream.read(min(length, 4*1024*1024))
            if not block:
                raise ValueError(f"Truncated native stream {path}")
            digest.update(block)
            length -= len(block)
    return digest.hexdigest()


def verify_native_sources(run, tr):
    records = read_json(run/"native_sources.json")["stages"]
    previous = None
    first = 1
    for row in records:
        local = run/"native_raw"/row["stage"]
        source = Path(row["native_source"])
        count = row["accepted_segments"]
        checkpoint = local/"final_state"/f"state_{count}"
        start, end = [], []
        for field in ("x", "v"):
            initial = field+"_initial.bin"
            start.append(sha256(local/"input"/initial))
            end.append(sha256(checkpoint/(field+".bin")))
            if (start[-1] != sha256(source/"input"/initial) or start[-1] != row[f"input_{field}_sha256"] or
                    end[-1] != sha256(Path(row["source_checkpoint"])/(field+".bin")) or end[-1] != row[f"end_{field}_sha256"]):
                raise ValueError(f"Native checkpoint {field} hash mismatch in {local}")
        if previous is not None and previous != start:
            raise ValueError(f"Discontinuous native restart in {local}")
        for field, shape in [("x", (count, tr.info["nodes"], 3)), ("rho", (count, tr.nf))]:
            filename = f"accepted_{field}.f64"
            path = local/filename
            length = int(np.prod(shape))*8
            if path.stat().st_size != length or sha256(path) != prefix_hash(source/filename, length):
                raise ValueError(f"Accepted {field} stream differs from its original native source in {local}")
            native = np.memmap(path, dtype="<f8", mode="r", shape=shape)
            for i in range(0, count, 16):
                stop = min(count, i+16)
                np.testing.assert_array_equal(native[i:stop], tr.data[field][first+i:first+stop])
            del native
        first += count
        previous = end
    if first != len(tr.t):
        raise ValueError("Source records do not cover every accepted configuration")
    return dict(native_stages=len(records), checkpoint_joins=len(records)-1, accepted_segments=first-1)


def verify_review(run, native_sources=False):
    tr = Trajectory(run/"standard_trajectory")
    folder = run/"review_seq"
    manifest = read_json(folder/"sequence_manifest.json")
    frames = manifest["frames"]
    if not manifest["geometry_audit_passed"] or manifest["vtu_cells"] != "P1 material tetrahedra":
        raise ValueError("Expected a geometrically audited P1 export")
    outer = np.array([r["outer_frame"] for r in frames])
    if not np.array_equal(outer, np.arange(len(tr.outer))):
        raise ValueError("Review frames must include every outer frame in time order")
    nodes, local = np.unique(tr.data["tri"], return_inverse=True)
    local = local.reshape(-1, 3) + 1
    owner = tr.data["body_id"][tr.data["tri"][:, 0]]
    coats = tr.data["surface_material"]
    opacity = read_json(run/"case_bundle/case.json")["visualization"].get("material_opacity", {})
    patches, faces, expected_opacity = [], [], {}
    for group in tr.info["groups"]:
        group_faces = owner == group["id"]
        for coat in np.unique(coats[group_faces]):
            patches.append(f"{group['name']}_coat_{coat}")
            faces.append(local[group_faces & (coats == coat)])
            if group["name"] in opacity:
                expected_opacity[patches[-1]] = round(opacity[group["name"]], 5)
    patch_sizes = [len(patch) for patch in faces]
    faces = np.vstack(faces)
    mtl = (folder/"coatings.mtl").read_text(encoding="ascii").splitlines()
    if [line[7:] for line in mtl if line.startswith("newmtl ")] != patches:
        raise ValueError("The coating library differs from the physical surface patches")
    actual_opacity = {}
    for line in mtl:
        if line.startswith("newmtl "):
            material = line[7:]
        elif line.startswith("d "):
            actual_opacity[material] = float(line[2:])
    if actual_opacity != expected_opacity:
        raise ValueError("The coating library has incorrect material opacities")
    tet_nodes, cells = np.unique(tr.data["tet"], return_inverse=True)
    cells = cells.reshape(-1, 4)
    rest = volumes(tr.data["x_ref"][tet_nodes], cells)
    smallest_det = np.inf
    for r in frames:
        i = r["accepted_frame"]
        f = tr.frame(i)
        if tr.outer[r["outer_frame"]] != i or not np.isclose(f.t_s, r["t_s"], rtol=0., atol=1e-14):
            raise ValueError(f"Frame has inconsistent accepted time at {r['ply']}")
        check_particles(folder/r["ply"], f, tr.nf)
        check_surface(folder/r["obj"], f.x[nodes], faces, patches, patch_sizes)
        volume = meshio.read(folder/r["vtu"])
        np.testing.assert_array_equal(volume.cells_dict["tetra"], cells)
        np.testing.assert_array_equal(volume.points, f.x[tet_nodes])
        det = volume.cell_data["det_F"][0]
        np.testing.assert_allclose(det, volumes(f.x[tet_nodes], cells)/rest, rtol=1e-12, atol=0.)
        smallest_det = min(smallest_det, float(det.min()))
    if smallest_det <= 0:
        raise ValueError("Export includes an inverted tetrahedron")
    target = run/"review_validation.json"
    result = dict(frames=len(frames), start_s=frames[0]["t_s"], end_s=frames[-1]["t_s"],
                            particles_per_frame=tr.nf, triangles_per_frame=len(faces), tetrahedra_per_frame=len(cells),
                            material_patches=patches, material_opacity=actual_opacity, minimum_exported_det_F=smallest_det,
                            manifest_sha256=sha256(folder/"sequence_manifest.json"))
    if native_sources:
        result["native_sources"] = verify_native_sources(run, tr)
    save_json(target, result)
    return target


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("run", type=Path)
    cli.add_argument("--native-sources", action="store_true", help="reopen the original CUDA streams and verify all restart joins")
    args = cli.parse_args()
    print(verify_review(args.run.resolve(), args.native_sources))
