"""Stationary G3 spheres with a metered bridge, outside the collision suite."""
import argparse
from dataclasses import replace
from math import pi, radians, sqrt
from pathlib import Path
import tempfile

import numpy as np

from sphbench.cases import construct, description
from sphbench.io import Paths, fingerprint, read_json, save_json
from sphbench.ir import load_arrays, stage_steps, validate, write_bundle
from sphbench.probes import Probe, components
from sphbench.probes_group3 import ball_collision
from sphbench.runner import execute
from sphbench.trajectory import Trajectory

from bridge_models import YoungLaplace, fitted_forces
from g3_inventory import CASE


def prepare(paths, target, layers, *, half_dt=False):
    """Start from an independently sampled cylinder. Do not seed the YL solution."""
    resolution = "standard"
    s = description(paths, CASE, resolution)
    radius = s["solids"][0]["radius"]
    gap = layers*s["resolutions"][resolution]["diameter"]
    volume = .05*radius**3
    s.update(case_id="bridge_reference_hold", description="Isolated bridge between fixed spheres",
             arms={"hold": {}}, probes={})
    s["fluid"] = [dict(name="bridge", shape="cylinder", center=[0., 0., 0.],
                       axis=[1., 0., 0.], height=gap, radius=sqrt(volume/(pi*gap)))]
    for ball, sign in zip(s["solids"], (-1, 1), strict=True):
        ball.update(center=[sign*(radius+gap/2), 0., 0.], fixed=True, velocity_m_s=[0., 0., 0.])
    s["stages"][0].update(duration_s=.024)
    if half_dt:
        s["stages"][0]["dt_s"] /= 2
    s["visualization"] = dict(bounds_m=[[-.008, -.004, -.004], [.008, .004, .004]], views=["xy"])
    return write_bundle(target, *construct(paths, s, "hold", resolution))


def summarize(run):
    case = validate(run/"case_bundle")
    meta, audit = read_json(run/"run_meta.json"), read_json(run/"audit.json")
    if (case["case_id"] != "bridge_reference_hold" or meta["status"] != "completed"
            or meta["solver"] != "sphipc_cpu"
            or meta["case_sha256"] != fingerprint(case)
            or audit.get("passed") is not True or audit.get("mass_budget_passed") is not True
            or any(audit.get(k) != 0 for k in ("fluid_solid_ccd_hits", "solid_solid_ccd_hits",
                                               "tet_inversion_failures"))):
        raise ValueError(f"Expected a completed and audited hold in {run}")
    tr = Trajectory(run/"standard_trajectory")
    arrays = load_arrays(run/"case_bundle", case)
    for key, field in (("x_initial", "x"), ("v_initial", "v"), ("mass", "mass"),
                       ("body_id", "body_id"), ("surface", "tri"), ("tets", "tet")):
        data = tr.data[field][0] if field in ("x", "v") else tr.data[field]
        if not np.array_equal(data, arrays[key]):
            raise ValueError(f"Hold trajectory differs from IR field {key} in {run}")
    p = case["physics"]
    _, left, right = case["groups"]
    x = tr.frame(0).x
    stage, = case["stages"]
    times = np.arange(stage_steps(stage)+1)*stage["dt_s"]
    if (len(tr.outer) != len(times) or not np.allclose(tr.t[tr.outer], times, atol=1e-12, rtol=0)
            or not tr.frame(-1).outer
            or not np.all(tr.data["x"][:, tr.nf:] == x[tr.nf:])):
        raise ValueError(f"Incomplete clock or moving spheres in {run}")
    x1, x2 = x[left["start"]:right["start"], 0], x[right["start"]:, 0]
    radius = float(np.ptp(x1)/2)
    gap = float(x2.min()-x1.max())
    volume = float(tr.data["mass"][:tr.nf].sum()/p["rho0"])
    layers = round(gap/p["diameter"])
    if layers not in (3, 4, 5):
        raise ValueError(f"Unexpected hold gap in {run}")
    dt = case["stages"][0]["dt_s"]
    paths = Paths()
    reference_dt = description(paths, CASE, "standard")["stages"][0]["dt_s"]
    with tempfile.TemporaryDirectory() as tmp:
        current = validate(prepare(paths, Path(tmp)/"bundle", layers, half_dt=dt < reference_dt))
    if current != case:
        raise ValueError(f"Hold differs from current input in {run}")
    theta, gamma = radians(p["equilibrium_angles"][0]), p["surface_tension"]
    v, d = volume/radius**3, gap/radius
    yl = YoungLaplace(v, theta).at_gap(d)
    w, b = fitted_forces(v, theta, d)
    scale = 2*pi*radius*gamma
    # Fixed outer clock gives equal weight to each interval, independent of
    # adaptive bisections. Use the final quarter and compare the prior quarter.
    tail = tr.outer[tr.t[tr.outer] > .75*tr.t[-1]+1e-12]
    previous = tr.outer[(tr.t[tr.outer] > .5*tr.t[-1]+1e-12) &
                        (tr.t[tr.outer] <= .75*tr.t[-1]+1e-12)]
    force = tr.data["wall_force_N"][:, 1:, 0]
    pull = (force[:, 0]-force[:, 1])/2
    speeds = np.linalg.norm(tr.data["v"][tail, :tr.nf], axis=2)
    opt = dict(bodies=["left", "right"], impact_speed_m_s=0.)
    # The collision probe is used only for connectivity, never restitution.
    probe = Probe(ball_collision, opt, case, tr, run)
    spanning = [probe.sample(i, replace(tr.frame(i), v=None))["film_bridge"] for i in tail]
    connected = sum(components(tr.frame(i).x[:tr.nf], p["diameter"])[0] == 1 for i in tail)
    if not all(spanning) or connected != len(tail):
        raise ValueError(f"Late-time force cannot be assigned to one intact bridge in {run}")
    rms = float(np.sqrt(np.mean(speeds**2)))
    mean = float(pull[tail].mean())
    return dict(run_id=run.name, resolution=case["resolution"], hashes=case["hashes"],
                executable_sha256=meta["solver_version"]["executable_sha256"],
                time_s=float(tr.t[-1]), outer_dt_s=dt,
                particles=tr.nf, dx_m=p["diameter"],
                radius_m=radius, volume_m3=volume, gap_m=gap,
                young_laplace_N=scale*yl.force, willett_N=scale*w, bagheri_N=scale*b,
                tail_frames=len(tail), tail_spanning_frames=sum(spanning),
                tail_single_component_frames=int(connected),
                previous_mean_N=float(pull[previous].mean()), tail_mean_N=mean,
                tail_difference_vs_yl_percent=100*(mean/(scale*yl.force)-1),
                tail_std_N=float(pull[tail].std()), tail_max_speed_m_s=float(speeds.max()),
                tail_rms_speed_m_s=rms, tail_We_R=p["rho0"]*rms*rms*radius/gamma,
                tail_Ca=p["rho0"]*p["nu"]*rms/gamma,
                tail_force_imbalance_N=float(abs(force[tail].sum(axis=1)).max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--layers", type=int, choices=(3, 4, 5), required=True)
    parser.add_argument("--half-dt", action="store_true")
    args = parser.parse_args()
    paths = Paths()
    with tempfile.TemporaryDirectory() as tmp:
        bundle = prepare(paths, Path(tmp)/"bundle", args.layers, half_dt=args.half_dt)
        run = execute(paths, bundle, "sphipc_cpu", args.out, preview=False, timeout_s=360)
    result = summarize(run)
    save_json(run/"hold.json", result)
    print(run, result)
