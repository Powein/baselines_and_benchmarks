from copy import deepcopy

import numpy as np
import trimesh

from .assets import fluid_sampler as fluid
from .assets.geometry import box_tets, elevate, exterior, quality, volumes
from .assets.registry import Registry
from .io import identifier, read_json


def description(paths, name):
    return read_json(paths.root / "cases" / (identifier(name) + ".json"))


def solid_geometry(spec, element, registry):
    if spec["shape"] == "asset":
        folder = registry.prepare(spec["asset"], spec["variant"])
        with np.load(folder / "mesh.npz", allow_pickle=False) as mesh:
            x, t, macro = mesh["x"], mesh["tets"], mesh["tet10"]
        if len(macro) and element == "p1":
            corners, cells = np.unique(macro[:, :4], return_inverse=True)
            x, t, macro = x[corners], cells.reshape(-1, 4), np.empty((0, 10), dtype=int)
    elif spec["shape"] == "box":
        x, t = box_tets(spec["lo"], spec["hi"], spec.get("cells", [1, 1, 1]))
        macro = np.empty((0, 10), dtype=int)
    else:
        raise ValueError(f"Unknown solid shape {spec['shape']}")
    if element == "p2p0" and not len(macro):
        x, t, macro = elevate(x, t)
    x = x + np.asarray(spec.get("translate_m", [0, 0, 0]))
    quality(x, t)
    return x, t, macro, exterior(t)


def fluid_geometry(spec, dx, bodies):
    shape = spec["shape"]
    if shape == "in_mesh":
        return fluid.sample_in_mesh_sdf(bodies[spec["body"]], dx, spec["clearance_m"])
    if shape == "bath":
        return fluid.sample_bath_avoiding_solids(spec["bounds"], [bodies[k] for k in spec["avoid"]], dx, spec["clearance_m"])
    if shape == "film":
        body = bodies[spec["body"]]
        mask = np.asarray(spec.get("faces", np.arange(len(body.faces))), dtype=int)
        return fluid.sample_surface_film(body, mask, spec["thickness_m"], dx, spec["clearance_m"])
    primitive = {"box": (fluid.sample_box, ["bounds"]), "sphere": (fluid.sample_sphere, ["center", "radius"]),
                 "cylinder": (fluid.sample_cylinder, ["center", "radius", "height"]),
                 "bridge": (fluid.sample_bridge, ["center", "radius", "neck_radius", "height"])}
    sample, keys = primitive[shape]
    return sample(*(spec[key] for key in keys), dx=dx)


def construct(paths, source, arm, resolution):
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
        x, cells, macro, tri = solid_geometry(s, element, registry)
        vertices, local = np.unique(tri, return_inverse=True)
        surfaces[s["name"]] = trimesh.Trimesh(x[vertices], local.reshape(-1, 3), process=False)
        masses = np.zeros(len(x))
        np.add.at(masses, cells.ravel(), np.repeat(s["density_kg_m3"] * volumes(x, cells) / 4, 4))
        fixed = np.full(len(x), s.get("fixed", False))
        if "fixed_below_y_m" in s:
            fixed |= x[:, 1] <= s["fixed_below_y_m"] + 1e-14
        solid_parts.append((s, "tet", x, masses, fixed, cells, macro, tri))
    for s in spec["fluid"]:
        sample = fluid_geometry(s, physics["diameter"], surfaces)
        n = len(sample.x)
        mass = sample.particle_mass(physics["rho0"])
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
                      surface=tri + start, surface_material=np.full(len(tri), s.get("coating_id", 0)))
        for field, prop in (("young", "young_Pa"), ("density", "density_kg_m3"), ("poisson", "poisson")):
            fields["tet_" + field] = np.full(len(cells), s.get(prop, 0))
        for name, val in fields.items():
            arrays.setdefault(name, []).append(val)
        start += n
    arrays = {name: np.concatenate(parts) for name, parts in arrays.items()}
    if not len(arrays["tet10"]):
        del arrays["tet10"]
    nf = sum(g["count"] for g in groups if g["kind"] == "fluid")
    if "active_initial" in spec:
        arrays["active_initial"] = np.asarray(spec["active_initial"])
    meta = {key: spec[key] for key in ("case_id", "description", "physics", "stages", "preflight", "emitters",
                                      "outflows", "probes", "visualization")}
    meta.update(ir_version="2.0", units="SI", arm_id=identifier(arm), resolution=identifier(resolution), groups=groups,
                counts=dict(nodes=start, liquid_slots=nf, initial_active_liquid=int(arrays.get("active_initial", np.ones(nf)).sum()),
                            collision_tetrahedra=len(arrays["tets"]), fem_tetrahedra=len(arrays.get("tet10", arrays["tets"])),
                            surface_triangles=len(arrays["surface"])))
    return meta, arrays
