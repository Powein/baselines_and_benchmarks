"""Read only the gel-ball geometry, material and inventory from the bench IR."""
from pathlib import Path
import tempfile

import numpy as np

from sphbench.io import Paths, fingerprint, read_json
from sphbench.ir import build, load_arrays, validate
from sphbench.probes import Probe
from sphbench.probes_group3 import ball_collision
from sphbench.trajectory import Trajectory


CASE = "g3_wet_soft_balls_collision"


def _inputs(arm, resolution, duration=None):
    with tempfile.TemporaryDirectory() as temp:
        folder = build(Paths(), CASE, arm, resolution, Path(temp)/"bundle", duration)
        meta = validate(folder)
        return meta, load_arrays(folder, meta, mmap=False)


def inventory(arm, resolution):
    """Report two coatings combined. Never treat their inventory as an isolated bridge."""
    case, a = _inputs(arm, resolution)
    groups = {g["name"]: slice(g["start"], g["start"]+g["count"]) for g in case["groups"]}
    if set(groups) != {"left", "right", "left_film", "right_film"}:
        raise ValueError("Expected two coated balls")
    left, right = groups["left"], groups["right"]
    x, v = a["x_initial"], a["v_initial"]
    radius = float(np.ptp(x[left, 0])/2)
    u = float(v[left, 0].mean() - v[right, 0].mean())
    for body in ("left", "right"):
        nodes, film = groups[body], groups[body+"_film"]
        if (not np.allclose(np.ptp(x[nodes], axis=0), 2*radius)
                or not np.allclose(v[nodes], v[nodes.start])
                or not np.allclose(v[film], v[nodes.start])):
            raise ValueError("Expected equal spheres with co-moving films")
    young, = np.unique(a["tet_young"])
    p = case["physics"]
    angle, = p["equilibrium_angles"]
    rho, gamma = p["rho0"], p["surface_tension"]
    nf = case["counts"]["initial_active_liquid"]
    if nf != case["counts"]["liquid_slots"] or nf == 0 or u <= 0 or p["gravity"] != 0:
        raise ValueError("Expected a zero-gravity wet collision")
    volume = float(a["mass"][:nf].sum()/rho)
    return dict(arm=arm, resolution=resolution, hashes=case["hashes"], particles=nf,
                radius_m=radius, young_Pa=float(young), gamma_N_m=gamma, theta_deg=angle,
                gap_m=float(x[right, 0].min()-x[left, 0].max()), speed_m_s=u,
                rho_kg_m3=rho, nu_m2_s=p["nu"], dx_m=p["diameter"],
                volume_m3=volume, volume_over_R3=volume/radius**3,
                particle_volume_m3=volume/nf, We_R=rho*u*u*radius/gamma,
                Ca=rho*p["nu"]*u/gamma, gamma_over_ER=gamma/(young*radius),
                eligible_static_bridge=False)


def endpoint(run):
    """Re-evaluate the existing slab probe at one archived wet endpoint."""
    case = validate(run/"case_bundle")
    meta = read_json(run/"run_meta.json")
    audit = read_json(run/"audit.json")
    summary = read_json(run/"summary.json")
    checks = ("fluid_solid_ccd_hits", "solid_solid_ccd_hits", "tet_inversion_failures")
    if (case["case_id"] != CASE or case["arm_id"] == "dry"
            or meta["solver"] not in ("sphipc_cuda", "sphipc_cpu")
            or meta["case_sha256"] != fingerprint(case)
            or meta["status"] != "completed" or summary["status"] != "completed"
            or audit.get("passed") is not True or audit.get("mass_budget_passed") is not True
            or any(audit.get(k) != 0 for k in checks)):
        raise ValueError(f"Expected an audited wet ball run in {run}")
    stage, = case["stages"]
    current, a = _inputs(case["arm_id"], case["resolution"], stage["duration_s"])
    for key in ("physics", "stages", "hashes", "input", "groups", "emitters", "outflows"):
        if case[key] != current[key]:
            raise ValueError(f"Different {key} from current IR in {run}")
    tr = Trajectory(run/"standard_trajectory")
    for name, data in (("mass", "mass"), ("surface", "tri"), ("body_id", "body_id"),
                       ("x_ref", "x_ref"), ("x_initial", "x"), ("v_initial", "v")):
        actual = tr.data[data][0] if data in ("x", "v") else tr.data[data]
        if not np.array_equal(actual, a[name]):
            raise ValueError(f"Different {name} in trajectory {run}")
    frame = tr.frame(-1)
    if not frame.outer or abs(frame.t_s-stage["duration_s"]) > 1e-12:
        raise ValueError(f"Incomplete endpoint in {run}")
    probe = Probe(ball_collision, current["probes"]["ball_collision"], current, tr, run)
    values = probe.sample(len(tr.t)-1, frame)
    fields = ("axial_skin_gap_m", "relative_velocity_m_s", "film_bridge", "bridge_mass_kg")
    for key in fields:
        if not np.isclose(values[key], summary["final_"+key], rtol=1e-9, atol=1e-14):
            raise ValueError(f"Endpoint {key} does not match run summary in {run}")
    return dict(run_id=run.name, solver=meta["solver"], case_sha256=meta["case_sha256"],
                executable_sha256=meta["solver_version"]["executable_sha256"],
                resolution=case["resolution"], arm=case["arm_id"], time_s=frame.t_s,
                eligible_static_bridge=False, **{k: values[k] for k in fields})
