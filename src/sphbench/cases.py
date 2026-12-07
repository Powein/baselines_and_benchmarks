from copy import deepcopy
import runpy

import numpy as np
import trimesh
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from .assets import fluid_sampler as fluid
from .assets.geometry import box_tets, elevate, exterior, quality, sphere_tets, volumes
from .assets.registry import Registry
from .assets.walls import cylinder_tets, wall_mesh
from .io import identifier, read_json


def catalog(paths):
    entries = {}
    for p in sorted((paths.root / "cases").rglob("*")):
        if (p.suffix not in (".json", ".py") or p.name.startswith("_")
                or p.relative_to(paths.root / "cases").parts[0] == "external_refs"):
            continue
        if identifier(p.stem) in entries:
            raise ValueError(f"Duplicate case ID {p.stem}")
        entries[p.stem] = p
    return entries


def description(paths, name, resolution="base"):
    path = catalog(paths)[identifier(name)]
    spec = read_json(path) if path.suffix == ".json" else runpy.run_path(str(path))["build_case"](resolution)
    if path.suffix == ".py":
        spec["builder_resolution"] = resolution
    if spec["case_id"] != name:
        raise ValueError(f"Case ID differs from catalog filename {path}")
    return spec


def solid_geometry(spec, element, registry):
    if spec["shape"] == "asset":
        folder = registry.prepare(spec["asset"], spec["variant"])
        with np.load(folder / "mesh.npz", allow_pickle=False) as mesh:
            x, t, macro = mesh["x"], mesh["tets"], mesh["tet10"]
        if len(macro) and element == "p1" and not spec.get("p1_subcells"):
            corners, cells = np.unique(macro[:, :4], return_inverse=True)
            x, t, macro = x[corners], cells.reshape(-1, 4), np.empty((0, 10), dtype=int)
    elif spec["shape"] == "tet_mesh":
        with np.load(spec["file"], allow_pickle=False) as mesh:
            x, t = mesh["x"], mesh["tets"]
        if (x.ndim != 2 or x.shape[1] != 3 or t.ndim != 2 or t.shape[1] != 4
                or t.dtype.kind not in "iu" or np.any(t < 0) or np.any(t >= len(x))):
            raise ValueError("Expected local vertex coordinates and P1 tetrahedral indices")
        macro = np.empty((0, 10), dtype=int)
    elif spec["shape"] == "box":
        x, t = box_tets(spec["lo"], spec["hi"], spec.get("cells", [1, 1, 1]))
        macro = np.empty((0, 10), dtype=int)
    elif spec["shape"] == "cylinder":
        x, t = cylinder_tets(spec)
        macro = np.empty((0, 10), dtype=int)
    elif spec["shape"] == "sphere":
        x, t = sphere_tets(spec["center"], spec["radius"], spec["cells"])
        macro = np.empty((0, 10), dtype=int)
    else:
        raise ValueError(f"Unknown solid shape {spec['shape']}")
    if (element == "p2p0" or spec.get("p1_subcells")) and not len(macro):
        x, t, macro = elevate(x, t)
    if element == "p1" and len(macro):
        macro = np.empty((0, 10), dtype=int)
    if "rotate_xyz_deg" in spec:
        x = Rotation.from_euler("xyz", spec["rotate_xyz_deg"], degrees=True).apply(x)
    x = x + np.asarray(spec.get("translate_m", [0, 0, 0]))
    quality(x, t)
    return x, t, macro, exterior(t)


def fluid_geometry(spec, dx, bodies):
    shape = spec["shape"]
    if shape == "spheres":
        drop = fluid.sample_sphere([0, 0, 0], spec["radius"], dx)
        centers = np.asarray(spec["centers"], dtype=float)
        if centers.ndim != 2 or centers.shape[1] != 3 or not len(centers) or not np.isfinite(centers).all():
            raise ValueError("A droplet group requires finite 3D centers")
        if len(centers) > 1 and cKDTree(centers).query(centers, k=2)[0][:, 1].min() < 2*spec["radius"]:
            raise ValueError("Droplet spheres must have disjoint interiors")
        return fluid.Samples((centers[:, None] + drop.x).reshape(-1, 3), len(centers)*drop.volume_m3)
    if shape == "in_mesh":
        return fluid.sample_in_mesh_sdf(bodies[spec["body"]], dx, spec["clearance_m"])
    if shape == "bath":
        return fluid.sample_bath_avoiding_solids(spec["bounds"], [bodies[k] for k in spec["avoid"]], dx,
                                                 spec["clearance_m"], radius=spec.get("radius_m"),
                                                 mesh_units=spec.get("mesh_units", False))
    if shape == "film":
        body = bodies[spec["body"]]
        mask = np.asarray(spec.get("faces", np.arange(len(body.faces))), dtype=int)
        return fluid.sample_surface_film(body, mask, spec["thickness_m"], dx, spec["clearance_m"])
    if shape == "hemisphere":
        r, center = spec["radius"], np.asarray(spec["center"])
        x = fluid.sample_box([center - [r, 0, r], center + [r, r, r]], dx).x
        return fluid.Samples(x[np.linalg.norm(x-center, axis=1) <= r], 2*np.pi*r**3/3)
    if shape == "cylinder":
        return fluid.sample_cylinder(spec["center"], spec["radius"], spec["height"], dx, spec.get("axis"))
    primitive = {"box": (fluid.sample_box, ["bounds"]), "sphere": (fluid.sample_sphere, ["center", "radius"]),
                 "spherical_shell": (fluid.sample_spherical_shell, ["center", "inner_radius", "outer_radius"]),
                 "bridge": (fluid.sample_bridge, ["center", "radius", "neck_radius", "height"])}
    sample, keys = primitive[shape]
    return sample(*(spec[key] for key in keys), dx=dx)


def construct(paths, source, arm, resolution):
    if source.get("builder_resolution", resolution) != resolution:
        raise ValueError(f"Request description(paths, case_id, '{resolution}') to resolve this builder's geometry and pool sizes")
    spec = deepcopy(source)
    physics = spec["physics"]
    physics.update(spec["resolutions"][resolution])
    for path, value in spec["arms"][arm].items():
        keys = path.split(".")
        node = spec
        for key in keys[:-1]:
            node = node[int(key)] if isinstance(node, list) else node[key]
        key = int(keys[-1]) if isinstance(node, list) else keys[-1]
        if isinstance(node, dict) and key not in node:
            raise ValueError(f"Unknown override {path}")
        node[key] = value
    parts, solid_parts, surfaces = [], [], {}
    element = physics["joint_solid"]
    registry = Registry(paths)
    for s in spec.get("sampling_surfaces", []):
        x, _, _, tri = solid_geometry(s, "p1", registry)
        vertices, local = np.unique(tri, return_inverse=True)
        surfaces[s["name"]] = trimesh.Trimesh(x[vertices], local.reshape(-1, 3), process=False)
    for s in spec["solids"]:
        if s["name"] in surfaces:
            raise ValueError(f"Duplicate surface name {s['name']}")
        if s.get("kind", "tet") == "wall":
            if s["shape"] == "cylinder_skin":
                x, _, _, tri = solid_geometry(dict(s, shape="cylinder"), element, registry)
                vertices, local = np.unique(tri, return_inverse=True)
                mesh = trimesh.Trimesh(x[vertices], local.reshape(-1, 3), process=False)
            else:
                mesh = wall_mesh(s)
                if "coating_id" in mesh.face_attributes:
                    s["coating_id"] = mesh.face_attributes["coating_id"]
            surfaces[s["name"]] = mesh
            solid_parts.append((s, "wall", mesh.vertices, np.ones(len(mesh.vertices)), np.ones(len(mesh.vertices), bool),
                                np.empty((0, 4), int), np.empty((0, 10), int), mesh.faces))
            continue
        x, cells, macro, tri = solid_geometry(s, element, registry)
        vertices, local = np.unique(tri, return_inverse=True)
        surfaces[s["name"]] = trimesh.Trimesh(x[vertices], local.reshape(-1, 3), process=False)
        centers = x[macro[:, :4] if len(macro) else cells].mean(axis=1)
        for name in ("density_kg_m3", "young_Pa", "poisson"):
            values = np.full(len(centers), s[name], dtype=float)
            for region in s.get("material_regions", []):
                lo, hi = region["bounds"]
                if name in region:
                    values[np.all((centers >= lo) & (centers <= hi), axis=1)] = region[name]
            s[name] = np.repeat(values, 8) if len(macro) else values
        masses = np.zeros(len(x))
        np.add.at(masses, cells.ravel(), np.repeat(s["density_kg_m3"] * volumes(x, cells) / 4, 4))
        fixed = np.full(len(x), s.get("fixed", False))
        if "fixed_below_y_m" in s:
            fixed |= x[:, 1] <= s["fixed_below_y_m"] + 1e-14
        if "fixed_above_y_m" in s:
            fixed |= x[:, 1] >= s["fixed_above_y_m"] - 1e-14
        if "fixed_bounds_m" in s:
            bounds = np.asarray(s["fixed_bounds_m"], dtype=float)
            if bounds.shape != (2,3) or not np.isfinite(bounds).all() or np.any(bounds[1] < bounds[0]):
                raise ValueError("Invalid fixed-node selection bounds")
            selected = ((x >= bounds[0]-1e-14) & (x <= bounds[1]+1e-14)).all(axis=1)
            if not selected.any():
                raise ValueError(f"Fixed-node bounds select no nodes of {s['name']}")
            fixed |= selected
        solid_parts.append((s, "tet", x, masses, fixed, cells, macro, tri))
    dx = physics["diameter"]
    activity = []
    for s in spec["fluid"]:
        if s["shape"] == "reserve":
            n = s["slots"]
            if type(n) is not int or n <= 0:
                raise ValueError("Fluid reserves need a positive integer slot count")
            sample = fluid.Samples(np.tile(s.get("parking_m", [0, 0, 0]), (n, 1)), n*dx**3)
        else:
            sample = fluid_geometry(s, dx, surfaces)
        n = len(sample.x)
        mass = sample.particle_mass(s.get("density_kg_m3", physics["rho0"]))
        activity.append(np.full(n, s["shape"] != "reserve", dtype=bool))
        parts.append((s, "fluid", sample.x, np.full(n, mass), np.zeros(n), np.empty((0, 4), int),
                      np.empty((0, 10), int), np.empty((0, 3), int)))
    parts.extend(solid_parts)
    arrays, groups, start = {}, [], 0
    for i, (s, kind, x, mass, fixed, cells, macro, tri) in enumerate(parts):
        n = len(x)
        g = dict(id=i, name=identifier(s["name"]), kind=kind, start=start, count=n)
        if kind == "tet":
            g["element"] = element
        groups.append(g)
        fields = dict(x_ref=x, x_initial=x, v_initial=np.broadcast_to(s.get("velocity_m_s", [0, 0, 0]), x.shape),
                      mass=mass, fixed=fixed, body_id=np.full(n, i), tets=cells + start, tet10=macro + start,
                      surface=tri + start, surface_material=np.broadcast_to(s.get("coating_id", 0), (len(tri),)))
        for field, prop in (("young", "young_Pa"), ("density", "density_kg_m3"), ("poisson", "poisson")):
            fields["tet_" + field] = np.broadcast_to(s.get(prop, 0), (len(cells),))
        for name, val in fields.items():
            arrays.setdefault(name, []).append(val)
        start += n
    arrays = {name: np.concatenate(parts) for name, parts in arrays.items()}
    if not len(arrays["tet10"]):
        del arrays["tet10"]
    nf = sum(g["count"] for g in groups if g["kind"] == "fluid")
    if "active_initial" in spec:
        arrays["active_initial"] = np.asarray(spec["active_initial"])
    elif any(s["shape"] == "reserve" for s in spec["fluid"]):
        arrays["active_initial"] = np.concatenate(activity)
    pools = {g["name"]: g for g in groups if g["kind"] == "fluid"}
    for e in spec["emitters"]:
        if "pool" in e:
            g = pools[e.pop("pool")]
            e.update(slot_first=g["start"], slot_count=g["count"])
    meta = {key: spec[key] for key in ("case_id", "description", "physics", "stages", "preflight", "emitters",
                                      "outflows", "probes", "visualization")}
    if "external_baselines" in spec:
        meta["external_baselines"] = spec["external_baselines"]
    meta.update(ir_version="2.0", units="SI", arm_id=identifier(arm), resolution=identifier(resolution), groups=groups,
                counts=dict(nodes=start, liquid_slots=nf, initial_active_liquid=int(arrays.get("active_initial", np.ones(nf)).sum()),
                            collision_tetrahedra=len(arrays["tets"]), fem_tetrahedra=len(arrays.get("tet10", arrays["tets"])),
                            surface_triangles=len(arrays["surface"])))
    return meta, arrays
