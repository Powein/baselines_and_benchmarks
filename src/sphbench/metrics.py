import csv
from pathlib import Path
import tempfile

import numpy as np

from .assets.geometry import volumes
from .io import read_json, save_json
from .probes import load_probes
from .trajectory import Trajectory


def endpoint_audit(run):
    tr = Trajectory(run / "standard_trajectory")
    cells = tr.data["tet"]
    minimum = None
    if len(cells):
        rest = volumes(tr.data["x_ref"], cells)
        minimum = min(float((volumes(tr.frame(i).x, cells) / rest).min()) for i in range(len(tr.t)))
    return dict(method="linear collision-tet endpoints", passed=None if minimum is None else minimum > 0,
                min_endpoint_det_F=minimum, min_segment_det_F=None, tet_inversion_failures=None,
                fluid_solid_ccd_hits=None, solid_solid_ccd_hits=None)


def measure(run):
    # Readers can continue using the last complete table while probes replay a long run.
    with tempfile.TemporaryDirectory(dir=run) as temp:
        table = Path(temp) / "metrics.csv"
        summary = _measure(run, table)
        table.replace(run / "metrics.csv")
        save_json(run / "summary.json", summary)
    return summary


def _measure(run, table):
    tr = Trajectory(run / "standard_trajectory")
    case = read_json(run / "case_bundle/case.json")
    caps = read_json(run / "capabilities.json")
    audit, cost = read_json(run / "audit.json"), read_json(run / "cost.json")
    nf, mass, cells = tr.nf, tr.data["mass"], tr.data["tet"]
    has_fluid = bool(nf and caps.get("fluid"))
    wall_ids = [g["id"] for g in case["groups"] if g["kind"] == "wall"]
    physical_mass = ~np.isin(tr.data["body_id"], wall_ids)
    rest = volumes(tr.data["x_ref"], cells)
    peak_speed, drift, initial_mass = None, None, None
    probes = load_probes(case, tr, run)
    common = ["frame", "t_s", "outer", "active_liquid", "active_mass_kg", "max_speed_m_s",
              "kinetic_energy_J", "min_collision_det_F", "mean_active_density_kg_m3"]
    columns, measured = [], {}
    with table.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        for i in range(len(tr.t)):
            frame = tr.frame(i)
            active = frame.active_fluid
            fluid_mass = float(mass[:nf][active].sum())
            if i == 0:
                initial_mass = fluid_mass
            if has_fluid and initial_mass and not (case["emitters"] or case["outflows"]):
                drift = max(drift or 0., abs(fluid_mass - initial_mass) / initial_mass)
            speed, ke = None, None
            if frame.v is not None and caps.get("velocities"):
                live = np.concatenate((active, np.ones(len(mass)-nf, bool)))
                speeds = np.linalg.norm(frame.v[live], axis=1)
                if len(speeds):
                    speed = float(speeds.max())
                    peak_speed = max(peak_speed or 0., speed)
                    inertial = physical_mass[live]
                    ke = float(.5 * np.dot(mass[live][inertial], speeds[inertial]**2))
            det = float((volumes(frame.x, cells) / rest).min()) if len(cells) else None
            rho = frame.rho[active] if has_fluid and caps.get("density") and frame.rho is not None else np.empty(0)
            finite = rho[np.isfinite(rho)]
            measured = {}
            for probe in probes:
                values = probe.sample(i, frame)
                if measured.keys() & values.keys() or values.keys() & set(common):
                    raise ValueError("Duplicate probe metric column")
                measured.update(values)
            if i == 0:
                columns = list(measured)
                writer.writerow(common+columns)
            elif measured.keys() != set(columns):
                raise ValueError("Probe columns changed between frames")
            if any(value is not None and (not np.isscalar(value) or not np.isfinite(value)) for value in measured.values()):
                raise ValueError("Probe metrics must be finite scalars or None")
            writer.writerow([i, frame.t_s, int(frame.outer), int(active.sum()) if has_fluid else None, fluid_mass if has_fluid else None,
                             speed, ke, det, float(finite.mean()) if len(finite) else None, *(measured[k] for k in columns)])
    target = sum(s["duration_s"] for s in case["stages"])
    final = float(tr.t[-1])
    complete = np.isclose(final, target, rtol=1e-12, atol=1e-14)
    status = "failed" if audit["passed"] is False else ("completed" if complete else "partial")
    summary = dict(case=case["case_id"], arm=case["arm_id"], solver=read_json(run / "run_meta.json")["solver"],
                   resolution=case["resolution"], status=status, completed_ratio=final/target, final_time_s=final,
                   target_time_s=target, active_liquid_mass_drift_rel=drift, max_speed_m_s=peak_speed,
                   geometry_audit_passed=audit["passed"], audit_method=audit["method"])
    for key in ("fluid_solid_ccd_hits", "solid_solid_ccd_hits", "tet_inversion_failures", "min_endpoint_det_F", "min_segment_det_F"):
        summary[key] = audit.get(key)
    for key in ("linear_collision_tet_failures", "min_linear_collision_segment_det_F"):
        if key in audit:
            summary[key] = audit[key]
    for key in ("spawn_clearance_failures", "spawned_particles", "despawned_particles", "max_active_particles", "upper_aabb_exits",
                "initial_kg", "spawned_kg", "despawned_kg", "final_kg", "mass_balance_error_kg", "mass_budget_passed"):
        if key in audit:
            summary[key] = audit[key]
    if "validation_window_s" in case:
        summary.update(full_duration_s=case["full_duration_s"], validation_window_s=case["validation_window_s"])
    reductions = {"final_"+k: v for k,v in measured.items()}
    for probe in probes:
        if probe.summary.keys() & reductions.keys():
            raise ValueError("Duplicate probe summary field")
        reductions.update(probe.summary)
    if summary.keys() & reductions.keys():
        raise ValueError("Probe summary shadows a standard field")
    summary.update({k: v.item() if isinstance(v, np.generic) else v for k,v in reductions.items()})
    for key in ("wall_time_s", "ms_per_outer_frame", "peak_vram_mib", "peak_ram_mib", "accepted_segments",
                "outer_frames", "bisection_rejections", "max_true_linear_residual"):
        summary[key] = cost.get(key)
    if not caps.get("peak_vram"):
        summary["peak_vram_mib"] = None
    summary["unavailable"] = {key: "N/A: inapplicable or not reported by this adapter"
                              for key, val in summary.items() if val is None}
    return summary
