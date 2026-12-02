"""Y-up analytic fixtures. Rigid surfaces have no volume degrees of freedom."""
import numpy as np
import trimesh

from .geometry import positive


def cylinder_tets(s):
    # A conforming disk of radial strips, extruded with the same diagonal on shared faces.
    sectors, rings, layers = s["sections"], s.get("rings", 2), s.get("layers", 1)
    angles = np.arange(sectors) * (2*np.pi / sectors)
    unit = np.column_stack((np.cos(angles), np.zeros(sectors), np.sin(angles)))
    bottom = np.vstack([np.zeros((1, 3)), *(unit * (i*s["radius"]/rings) for i in range(1, rings+1))])
    ids = np.arange(1, len(bottom)).reshape(rings, sectors)
    faces = [[np.zeros(sectors, int), ids[0], np.roll(ids[0], -1)]]
    for lo, hi in zip(ids, ids[1:]):
        faces.extend([[lo, hi, np.roll(hi, -1)], [lo, np.roll(hi, -1), np.roll(lo, -1)]])
    a, b, c = np.sort(np.concatenate([np.array(f).T for f in faces]), axis=1).T
    n = len(bottom)
    prism = np.vstack([np.column_stack(v) for v in ((a,b,c,c+n), (a,b,b+n,c+n), (a,a+n,b+n,c+n))])
    x = np.vstack([bottom + [0, y, 0] for y in np.linspace(-.5, .5, layers+1)*s["height"]]) + s["center"]
    return x, positive(x, np.vstack([prism+i*n for i in range(layers)]))


def _round_wall(s):
    """Revolve a (radius, axial height) meridian in local +Z, then pose it in world space."""
    r, h, sides = s["radius"], s["height"], s.get("sections", 32)
    if not (r > 0 and h > 0 and sides >= 3):
        raise ValueError("Invalid wall radius, height or facet count")
    lo, hi = -.5*h, .5*h
    shape = s["shape"]
    if shape == "cone_post":
        stem, lip, angle = s["stem_radius"], s.get("rim_thickness_m", .1*r), s["cap_angle_deg"]
        if not (0 < stem < r and 0 < lip < h and 0 <= angle < 90):
            raise ValueError("Invalid stem, rim thickness or cone cap inclination")
        # For a post the specified centre denotes the circular rim plane.
        profile = [(0,-h),(stem,-h),(stem,-lip),(r,-lip),(r,0),(0,r*np.tan(np.deg2rad(angle)))]
    elif shape == "tube":
        outer, cap = s["outer_radius"], s.get("cap_thickness_m", 0.)
        if not (r < outer and 0 <= cap < h):
            raise ValueError("Tube needs positive wall thickness and a cap thinner than its length")
        layers = s.get("axial_segments", 1)
        if not isinstance(layers,int) or layers < 1:
            raise ValueError("Tube axial_segments must be a positive integer")
        profile = [(outer,z) for z in np.linspace(lo,hi,layers+1)]
        profile += [(r,z) for z in np.linspace(hi,lo+cap,layers+1)]
        profile += [(0,lo+cap),(0,lo)] if cap else []
        profile.append(profile[0])
    else:
        profile = [(0,lo),(r,lo),(r,hi)]
        if shape == "cylinder":
            profile.append((0,hi))
    mesh = trimesh.creation.revolve(profile, sections=sides)
    if shape == "cup":
        mesh.invert()
    if shape == "tube" and "inner_coating_id" in s:
        normals, radial = mesh.face_normals[:, :2], mesh.triangles_center[:, :2]
        inner = np.einsum("ij,ij->i", normals, radial) < -.5*r
        coats = np.broadcast_to(s.get("coating_id", 0), (len(inner),)).copy()
        coats[inner] = s["inner_coating_id"]
        mesh.face_attributes["coating_id"] = coats
    axis = np.asarray(s.get("axis", [0, 1, 0]), float)
    length = np.linalg.norm(axis)
    if axis.shape != (3,) or not np.isfinite(length) or length == 0:
        raise ValueError("Wall axis must be finite and nonzero")
    mesh.apply_transform(trimesh.geometry.align_vectors([0,0,1], axis/length))
    mesh.apply_translation(s["center"])
    return mesh


def wall_mesh(s):
    shape = s["shape"]
    if shape in ("plane", "tank", "rim", "box"):
        lo, hi = np.asarray(s["lo"]), np.asarray(s["hi"])
        if shape == "plane":
            x = [[lo[0], lo[1], lo[2]], [lo[0], lo[1], hi[2]], [hi[0], lo[1], hi[2]], [hi[0], lo[1], lo[2]]]
            mesh = trimesh.Trimesh(x, [[0,1,2], [0,2,3]], process=False)
        else:
            mesh = trimesh.creation.box(extents=hi-lo)
            mesh.apply_translation((hi+lo)/2)
            if shape in ("rim", "tank"):
                mesh.update_faces(abs(mesh.face_normals[:, 1]) < .5 if shape == "rim" else mesh.face_normals[:, 1] < .5)
                mesh.remove_unreferenced_vertices()
                mesh = trimesh.Trimesh(mesh.vertices, mesh.faces[:, ::-1], process=False)
    elif shape == "sphere":
        mesh = trimesh.creation.icosphere(subdivisions=s.get("subdivisions", 2), radius=s["radius"])
        mesh.apply_translation(s["center"])
    elif shape in ("tube", "cylinder", "cup", "cone_post"):
        mesh = _round_wall(s)
    elif shape == "mesh":
        faces = np.asarray(s["faces"])
        if (faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu" or
                np.any(faces < 0) or np.any(faces >= len(s["vertices"]))):
            raise ValueError("Invalid local triangle indices for a rigid wall")
        mesh = trimesh.Trimesh(s["vertices"], s["faces"], process=False)
    else:
        raise ValueError(f"Unknown wall shape {shape}")
    mesh.apply_translation(s.get("translate_m", [0, 0, 0]))
    if not len(mesh.faces) or not np.isfinite(mesh.vertices).all() or np.any(mesh.area_faces <= 0):
        raise ValueError("Rigid wall requires finite nondegenerate triangles")
    return mesh
