import tempfile
from pathlib import Path

import meshio
import numpy as np
from matplotlib.colors import to_rgb

from .assets.geometry import volumes
from .io import read_json, save_json
from .trajectory import Trajectory


def _particles(path, frame, nf):
    ids = np.flatnonzero(frame.active_fluid)
    if nf > np.iinfo(np.int32).max:
        raise ValueError("PLY particle_id exceeds signed 32-bit range")
    fields = ["x", "y", "z", "vx", "vy", "vz", "speed", "rho"]
    records = np.empty(len(ids), dtype=[(k, "<f8") for k in fields] + [("particle_id", "<i4")])
    v = frame.v[ids] if frame.v is not None else np.full((len(ids), 3), np.nan)
    for k, column in zip(fields[:6], (*frame.x[ids].T, *v.T)):
        records[k] = column
    records["speed"] = np.linalg.norm(v, axis=1)
    records["rho"] = frame.rho[ids] if frame.rho is not None else np.nan
    records["particle_id"] = ids
    with path.open("wb") as f:
        header = ["ply", "format binary_little_endian 1.0", f"element vertex {len(ids)}",
                  *("property double " + k for k in fields), "property int particle_id", "end_header"]
        f.write(("\n".join(header) + "\n").encode("ascii"))
        records.tofile(f)


def _solid(path, frame, nodes, faces, patches):
    with path.open("w", encoding="ascii") as f:
        f.write("mtllib coatings.mtl\n")
        np.savetxt(f, frame.x[nodes], fmt="v %.17g %.17g %.17g")
        for name, selected in patches:
            f.write(f"g {name}\nusemtl {name}\n")
            np.savetxt(f, faces[selected] + 1, fmt="f %d %d %d")


def export_review(run, stride=1, with_tets=False):
    if stride < 1:
        raise ValueError("Review stride must be positive")
    tr = Trajectory(run / "standard_trajectory")
    d = tr.data
    nodes, faces = np.unique(d["tri"], return_inverse=True)
    faces = faces.reshape(-1, 3)
    tet_nodes, cells = np.unique(d["tet"], return_inverse=True)
    cells = cells.reshape(-1, 4)
    rest = volumes(d["x_ref"][tet_nodes], cells)
    groups = tr.info["groups"]
    by_body = d["body_id"][d["tri"][:, 0]]
    patches, materials = [], []
    for g in groups:
        mask = by_body == g["id"]
        for coating in np.unique(d["surface_material"][mask]):
            name = f"{g['name']}_coat_{coating}"
            patches.append((name, mask & (d["surface_material"] == coating)))
            vis = tr.info["visualization"]
            body_color = vis.get("body_colors", {}).get(g["name"], "#b88b63")
            rgb = to_rgb(vis.get("coating_colors", {}).get(str(coating), body_color))
            material = f"newmtl {name}\nKd {rgb[0]:.5f} {rgb[1]:.5f} {rgb[2]:.5f}\n"
            opacity = vis.get("material_opacity", {}).get(g["name"])
            if opacity is not None:
                material += f"d {opacity:.5f}\n"
            materials.append(material)
    target = run / "review_seq"
    frames = []
    with tempfile.TemporaryDirectory(dir=run) as temp:
        folder = Path(temp) / "sequence"
        folder.mkdir()
        (folder / "coatings.mtl").write_text("\n".join(materials), encoding="ascii")
        for j in sorted(set(range(0, len(tr.outer), stride)) | {len(tr.outer)-1}):
            i = int(tr.outer[j])
            frame = tr.frame(i)
            label = f"{j:06d}"
            row = dict(outer_frame=j, accepted_frame=i, t_s=frame.t_s)
            row["ply"] = f"fluid_{label}.ply"
            _particles(folder / row["ply"], frame, tr.nf)
            if len(faces):
                row["obj"] = f"solid_{label}.obj"
                _solid(folder / row["obj"], frame, nodes, faces, patches)
            if with_tets and len(cells):
                row["vtu"] = f"solid_tet_{label}.vtu"
                x = frame.x[tet_nodes]
                meshio.write_points_cells(folder / row["vtu"], x, [("tetra", cells)],
                                          cell_data={"det_F": [volumes(x, cells) / rest]})
            frames.append(row)
        vtu_kind = None
        if with_tets and len(cells):
            vtu_kind = "straight collision subcells of P2/P0" if "tet10" in d else "P1 material tetrahedra"
        audit = read_json(run/"audit.json") if (run/"audit.json").is_file() else {}
        save_json(folder / "sequence_manifest.json", dict(version=1, units="SI", up="Y", frames=frames,
                  vtu_cells=vtu_kind, geometry_audit_passed=audit.get("passed"),
                  density="kg/m^3; NaN when unavailable", velocity="m/s; NaN when unavailable",
                  det_F="linear collision tetrahedron relative to x_ref", coordinates="world-space metres"))
        backup = Path(temp) / "old"
        if target.exists():
            previous = read_json(target / "sequence_manifest.json")
            owned = {"sequence_manifest.json", "coatings.mtl"}
            owned.update(r[k] for r in previous["frames"] for k in ("ply", "obj", "vtu") if k in r)
            if any(p.name not in owned for p in target.iterdir()):
                raise ValueError(f"Review folder also contains user files: {target}")
            target.rename(backup)
        try:
            folder.rename(target)
        except OSError:
            if backup.exists():
                backup.rename(target)
            raise
    return target
