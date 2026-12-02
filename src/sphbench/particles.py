"""Phase 0 boundary records in SI. Schedules share one native outer clock."""
import numpy as np


def dynamic(case):
    counts = case["counts"]
    return bool(case["emitters"] or case["outflows"] or "active_initial" in case.get("input", {})
                or counts["initial_active_liquid"] != counts["liquid_slots"])


def _vector(record, key):
    v = np.asarray(record[key], float)
    if v.shape != (3,) or not np.isfinite(v).all():
        raise ValueError(f"Invalid boundary vector {key}")
    return v


def _window(record):
    start, end = record["t_start"], record["t_end"]
    if not np.isfinite([start, end]).all() or not 0 <= start <= end:
        raise ValueError("Invalid particle boundary time window")
    return start, end


def validate_boundaries(case, fixed):
    if not dynamic(case):
        return
    if len(case["stages"]) != 1:
        raise ValueError("Dynamic particle pools require a single stage. Use emitter/outflow time windows within it.")
    nf = case["counts"]["liquid_slots"]
    if not nf:
        raise ValueError("Particle boundaries need fluid slots")
    owned = np.zeros(nf, bool)
    for e in case["emitters"]:
        start, end = _window(e)
        _vector(e, "origin")
        n, u, velocity = (_vector(e, key) for key in ("normal", "tangent", "velocity"))
        spacing, clearance, p1, p2 = (e[k] for k in ("spacing", "clearance", "p1", "p2"))
        if (not np.isfinite([spacing, clearance, p1, p2]).all() or min(spacing, clearance, p1) <= 0
                or start == end or e["recycle"] not in (0, 1) or e["shape"] not in ("disk", "rect")
                or (p2 != 0 if e["shape"] == "disk" else p2 <= 0)
                or np.linalg.norm(np.cross(n, u)) <= 1e-12*np.linalg.norm(n)*np.linalg.norm(u)
                or np.dot(n, velocity) <= 0):
            raise ValueError("Invalid emitter geometry, velocity or schedule")
        first, count = e["slot_first"], e["slot_count"]
        if not isinstance(first, int) or not isinstance(count, int) or not 0 <= first < first+count <= nf:
            raise ValueError("Invalid emitter slot range")
        span = slice(first, first+count)
        if owned[span].any() or fixed[span].any():
            raise ValueError("Emitter slots overlap or include fixed nodes")
        owned[span] = True
    for o in case["outflows"]:
        _window(o)
        if o["kind"] not in ("inside_aabb", "outside_aabb") or np.any(_vector(o, "min") > _vector(o, "max")):
            raise ValueError("Invalid outflow box")


def write_boundaries(job, case):
    emitters = ([e["shape"], *e["origin"], *e["normal"], *e["tangent"], e["p1"], e["p2"], *e["velocity"],
                 e["t_start"], e["t_end"], e["spacing"], e["clearance"], int(e["recycle"]), e["slot_first"], e["slot_count"]]
                for e in case["emitters"])
    outflows = ([o["kind"], *o["min"], *o["max"], o["t_start"], o["t_end"]] for o in case["outflows"])
    for name, rows in (("emitters", emitters), ("outflows", outflows)):
        if case[name]:
            (job / (name + ".txt")).write_text("".join(" ".join(map(str, row)) + "\n" for row in rows), encoding="ascii")
