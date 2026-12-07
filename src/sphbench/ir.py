"""Portable little-endian arrays, validated independently of their producing case builder."""
import hashlib
import tempfile
from pathlib import Path

import numpy as np

from .assets.geometry import EDGES, SUBTETS, volumes
from .cases import construct, description
from .io import fingerprint, identifier, read_json, save_json, sha256
from .particles import validate_boundaries
from .view_settings import validate_visualization

DTYPES = {k: "<f8" for k in ("x_ref", "x_initial", "v_initial", "mass", "tet_young", "tet_poisson", "tet_density")}
DTYPES.update({k: "<i8" for k in ("body_id", "surface", "surface_material", "tets", "tet10")})
DTYPES.update(fixed="|u1", active_initial="|u1")


def stage_steps(stage):
    dt, end = stage["dt_s"], stage["duration_s"]
    if not np.isfinite([dt, end]).all() or min(dt, end) <= 0:
        raise ValueError("Stage duration and dt must be finite and positive")
    steps = round(end / dt)
    if not steps or not np.isclose(steps * dt, end, rtol=1e-12, atol=0):
        raise ValueError("Stage duration must be a whole number of outer steps")
    return steps


def shapes(meta):
    c = meta["counts"]
    n, nf, nt, ns = (c[k] for k in ("nodes", "liquid_slots", "collision_tetrahedra", "surface_triangles"))
    out = dict(x_ref=(n, 3), x_initial=(n, 3), v_initial=(n, 3), mass=(n,), fixed=(n,), body_id=(n,),
               surface=(ns, 3), surface_material=(ns,), tets=(nt, 4), tet_young=(nt,), tet_poisson=(nt,), tet_density=(nt,))
    macro = meta["physics"].get("joint_solid") == "p2p0" and nt > 0
    if macro:
        out["tet10"] = (c["fem_tetrahedra"], 10)
    if nt != c["fem_tetrahedra"] * (8 if macro else 1):
        raise ValueError("Inconsistent FEM and collision cell counts")
    if "active_initial" in meta["input"]:
        out["active_initial"] = (nf,)
    return out


def load_arrays(folder, meta, *, mmap=True):
    arrays = {}
    for name, shape in shapes(meta).items():
        path = folder / "input" / (name + ".bin")
        if mmap and np.prod(shape):
            arrays[name] = np.memmap(path, DTYPES[name], "r", shape=shape)
        else:
            arrays[name] = np.fromfile(path, DTYPES[name]).reshape(shape)
    return arrays


def domain_hashes(a, nf):
    liquid, solid = {}, {}
    for k in ("x_ref", "x_initial", "v_initial", "mass", "fixed"):
        liquid[k] = hashlib.sha256(np.ascontiguousarray(a[k][:nf])).hexdigest()
        solid[k] = hashlib.sha256(np.ascontiguousarray(a[k][nf:])).hexdigest()
    for k in ("tets", "tet10", "surface", "surface_material", "tet_density", "tet_young", "tet_poisson"):
        if k in a:
            values = a[k] - nf if k in ("tets", "tet10", "surface") else a[k]
            solid[k] = hashlib.sha256(np.ascontiguousarray(values, dtype=DTYPES[k])).hexdigest()
    if "active_initial" in a:
        liquid["active_initial"] = hashlib.sha256(a["active_initial"]).hexdigest()
    return dict(solids_sha256=fingerprint(solid), initial_liquid_sha256=fingerprint(liquid))


def validate(folder):
    folder = Path(folder)
    m = read_json(folder / "case.json")
    if m["ir_version"] != "2.0" or m["units"] != "SI":
        raise ValueError("Expected Benchmark IR 2.0 in SI")
    for key in ("case_id", "arm_id", "resolution"):
        identifier(m[key])
    c, desired = m["counts"], shapes(m)
    n, nf = c["nodes"], c["liquid_slots"]
    actual = {p.stem for p in (folder / "input").glob("*.bin")}
    if n <= 0 or not 0 <= nf <= n or set(m["input"]) != set(desired) or actual != set(desired):
        raise ValueError("Invalid IR array inventory or counts")
    for name, shape in desired.items():
        entry, path = m["input"][name], folder / "input" / (name + ".bin")
        if (entry["dtype"] != DTYPES[name] or tuple(entry["shape"]) != shape or
                path.stat().st_size != np.prod(shape) * np.dtype(DTYPES[name]).itemsize or sha256(path) != entry["sha256"]):
            raise ValueError(f"Invalid array shape, type or hash: input.{name}")
    a = load_arrays(folder, m, mmap=False)
    if (any(not np.isfinite(v).all() for v in a.values() if v.dtype.kind == "f") or
            np.any(a["mass"] <= 0) or np.any(a["fixed"] > 1)):
        raise ValueError("Invalid nodal data")
    active = a.get("active_initial")
    if (active is not None and np.any(active > 1)) or c["initial_active_liquid"] != (nf if active is None else int(active.sum())):
        raise ValueError("Invalid initial activity")
    start, names = 0, set()
    for i, g in enumerate(m["groups"]):
        end = start + g["count"]
        if (identifier(g["name"]) in names or g["kind"] not in ("fluid", "tet", "wall") or
                (g["kind"] == "fluid" and end > nf) or (g["kind"] != "fluid" and start < nf) or
                g["id"] != i or g["start"] != start or not start < end <= n or np.any(a["body_id"][start:end] != i)):
            raise ValueError("Groups must partition fluid-first arrays")
        names.add(g["name"])
        start = end
    if start != n:
        raise ValueError("Missing node group")
    for name in ("surface", "tets", "tet10"):
        if name in a:
            if np.any(a[name] < nf) or np.any(a[name] >= n):
                raise ValueError(f"Invalid global solid indices: {name}")
            tags = a["body_id"][a[name]]
            if np.any(tags != tags[:, :1]):
                raise ValueError(f"Cell crosses body groups: {name}")
    for g in m["groups"]:
        if g["kind"] == "wall" and (not a["fixed"][g["start"]:g["start"]+g["count"]].all()
                                    or np.any(a["body_id"][a["tets"][:, 0]] == g["id"])):
            raise ValueError("Rigid wall bodies require fixed nodes and surface triangles only")
    if (np.any(a["tet_young"] <= 0) or np.any(a["tet_density"] <= 0) or
            np.any(a["tet_poisson"] <= -1) or np.any(a["tet_poisson"] >= .5)):
        raise ValueError("Invalid elastic material")
    if np.any(volumes(a["x_ref"], a["tets"]) <= 0) or np.any(volumes(a["x_initial"], a["tets"]) <= 0):
        raise ValueError("Nonpositive rest or initial tetrahedral volume")
    if "tet10" in a:
        for start in range(0, len(a["tet10"]), 8192):
            macro = a["tet10"][start:start + 8192]
            children = macro[:, SUBTETS].reshape(-1, 4)
            actual = a["tets"][start*8:start*8 + len(children)]
            if not np.array_equal(np.sort(children, axis=1), np.sort(actual, axis=1)):
                raise ValueError("tet10 edge order / collision children mismatch")
            midpoints = a["x_ref"][macro[:, EDGES]].mean(axis=2)
            if not np.allclose(midpoints, a["x_ref"][macro[:, 4:]], rtol=1e-12, atol=1e-14):
                raise ValueError("Invalid P2 reference edge midpoints")
    if np.any(a["surface_material"] < 0) or np.any(a["surface_material"] >= len(m["physics"]["equilibrium_angles"])):
        raise ValueError("Unknown surface coating")
    if not m["stages"] or len({identifier(s["name"]) for s in m["stages"]}) != len(m["stages"]):
        raise ValueError("Provide distinct stage names")
    solid_names = {g["name"] for g in m["groups"] if g["kind"] != "fluid"}
    for stage in m["stages"]:
        stage_steps(stage)
        for law in [*stage.get("prescribed_supports", []), *stage.get("applied_loads", [])]:
            if law["body"] not in solid_names:
                raise ValueError(f"Unknown driven solid {law['body']}")
    validate_boundaries(m, a["fixed"])
    validate_visualization(m["visualization"])
    if domain_hashes(a, nf) != m["hashes"]:
        raise ValueError("Liquid / solid fingerprint mismatch")
    return m


def write_bundle(target, meta, arrays):
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        raise FileExistsError(f"Bundle already exists: {target}")
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        bundle = Path(temp) / "bundle"
        inputs = bundle / "input"
        inputs.mkdir(parents=True)
        (bundle / ".gitignore").write_text("*\n", encoding="ascii")
        meta = dict(meta, input={})
        encoded = {}
        for name, values in arrays.items():
            if np.dtype(DTYPES[name]).kind in "iu" and np.asarray(values).dtype.kind not in "iub":
                if not np.equal(values, np.floor(values)).all():
                    raise ValueError(f"Nonintegral values in {name}")
            if name in ("fixed", "active_initial") and not np.isin(values, (0, 1)).all():
                raise ValueError(f"Invalid mask values in {name}")
            a = np.ascontiguousarray(values, dtype=DTYPES[name])
            path = inputs / (name + ".bin")
            a.tofile(path)
            encoded[name] = a
            meta["input"][name] = dict(dtype=DTYPES[name], shape=list(a.shape), sha256=sha256(path))
        meta["hashes"] = domain_hashes(encoded, meta["counts"]["liquid_slots"])
        save_json(bundle / "case.json", meta)
        validate(bundle)
        bundle.rename(target)
    return target


def build(paths, name, arm, resolution, target, window_s=None):
    source = description(paths, name, resolution)
    meta, arrays = construct(paths, source, arm or source["baseline_arm"], resolution)
    if window_s is not None:
        full = sum(s["duration_s"] for s in meta["stages"])
        if not 0 < window_s <= full + 1e-14:
            raise ValueError(f"Validation window must be positive and within {full:g} s")
        end, prefix = 0., []
        for stage in meta["stages"]:
            duration = min(stage["duration_s"], window_s-end)
            if duration <= 1e-14:
                break
            shortened = dict(stage, duration_s=duration)
            stage_steps(shortened)
            prefix.append(shortened)
            end += duration
        meta.update(stages=prefix, validation_window_s=window_s, full_duration_s=full)
    return write_bundle(target, meta, arrays)


def _leaves(obj, prefix=""):
    if isinstance(obj, dict) and obj or isinstance(obj, list) and obj:
        entries = obj.items() if isinstance(obj, dict) else enumerate(obj)
        for key, val in entries:
            yield from _leaves(val, f"{prefix}.{key}" if prefix else str(key))
    else:
        yield prefix, obj


def verify_controls(bundles, baseline, varied_fields, expected_invariants=()):
    """Compare every semantic leaf and actual binary payload before launching any solver."""
    controls, domain = {}, {}
    per_arm_invariants = isinstance(expected_invariants, dict)
    for bundle in bundles:
        m = validate(bundle)
        arm = m.pop("arm_id")
        if arm in controls:
            raise ValueError(f"Duplicate arm {arm}")
        domain[arm] = m.pop("hashes")
        if not per_arm_invariants:
            for key in expected_invariants:
                m.setdefault("invariants", {})[key] = domain[arm][key]
        controls[arm] = dict(_leaves(m))
    reference = controls[baseline]
    known = set().union(*(c.keys() for c in controls.values()))
    per_arm = isinstance(varied_fields, dict)
    if per_arm and set(varied_fields) != set(controls) - {baseline}:
        raise ValueError("Provide control allowances for each non-baseline arm")
    if per_arm_invariants and set(expected_invariants) != set(controls) - {baseline}:
        raise ValueError("Provide domain invariants for each non-baseline arm")
    def expand(fields):
        allowed = set()
        for key in fields:
            if key.startswith("input.") and key[6:] in DTYPES:
                # Geometry controls may change the length and bytes of this named array.
                allowed.update(k for k in known if k.startswith((key+".shape.", key+".sha256")))
                if key+".dtype" not in reference or any(key+".dtype" not in c for c in controls.values()):
                    allowed.update({key+".dtype"} & known)
            elif key in known and not key.startswith("invariants."):
                allowed.add(key)
            else:
                raise ValueError(f"Unknown or protected control leaf: {key}")
        return allowed
    changes = {}
    for arm, candidate in controls.items():
        if per_arm_invariants:
            for key in expected_invariants.get(arm, ()):
                if key not in domain[baseline] or domain[arm][key] != domain[baseline][key]:
                    raise ValueError(f"Domain invariant differs in {arm}: {key}")
        allowed = expand(varied_fields.get(arm, []) if per_arm else varied_fields)
        diff = {k for k in reference.keys() | candidate.keys()
                if k not in reference or k not in candidate or reference[k] != candidate[k]}
        if diff - allowed:
            raise ValueError(f"Undeclared control differences in {arm}: {', '.join(sorted(diff - allowed))}")
        if arm != baseline and allowed and not diff:
            raise ValueError(f"Arm {arm} does not vary a declared field")
        changes[arm] = sorted(diff)
    return dict(baseline_arm=baseline, varied_fields=varied_fields, differences=changes,
                fingerprints={arm: fingerprint(v) for arm, v in controls.items()})
