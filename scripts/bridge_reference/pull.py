"""Open the same metered sphere bridge at a controlled rate after relaxation."""
import argparse
import csv
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import tempfile

import numpy as np

from sphbench.io import Paths, fingerprint, read_json, save_json
from sphbench.ir import load_arrays, stage_steps, validate, verify_controls, write_bundle
from sphbench.probes import Probe, components
from sphbench.probes_group3 import ball_collision
from sphbench.runner import execute, run_id
from sphbench.trajectory import Trajectory

from bridge_models import YoungLaplace, rupture
from hold import prepare as prepare_hold


VARIED = {
    "neutral": ["physics.equilibrium_angles.0"],
    "zero_gamma": ["physics.surface_tension"],
    "half_dt": ["stages.0.dt_s", "stages.1.dt_s"],
    "slower": ["stages.1.duration_s", "stages.1.prescribed_supports.0.velocity.0",
               "stages.1.prescribed_supports.1.velocity.0"],
}


def prepare(paths, out):
    source = prepare_hold(paths, out/"hold", 4)
    initial = validate(source)
    arrays = load_arrays(source, initial)
    bundles = {}
    for arm in ("wet", *VARIED):
        case = deepcopy(initial)
        case.update(case_id="bridge_reference_pull", arm_id=arm,
                    description="Metered sphere bridge under prescribed opening")
        if arm == "neutral":
            case["physics"]["equilibrium_angles"][0] = 90.
        if arm == "zero_gamma":
            case["physics"]["surface_tension"] = 0.
        rest, = case["stages"]
        if arm == "half_dt":
            rest["dt_s"] /= 2
        speed = .0125 if arm == "slower" else .025
        laws = [dict(body=name, kind="translate", velocity=[v, 0., 0.], origin_m=[0., 0., 0.])
                for name, v in (("left", -speed), ("right", speed))]
        case["stages"].append(dict(name="pull", dt_s=rest["dt_s"], duration_s=.0012/speed,
                                   prescribed_supports=laws))
        bundles[arm] = write_bundle(out/"bundles"/arm, case, arrays)
    controls = verify_controls(bundles.values(), "wet", VARIED, ["solids_sha256", "initial_liquid_sha256"])
    save_json(out/"controls.json", controls)
    return bundles


def run(paths, root, arms, verify_only):
    out = (root/run_id()).resolve()
    bundles = prepare(paths, out)
    print(out, flush=True)
    if verify_only:
        return
    for arm in arms:
        print(arm, flush=True)
        result = execute(paths, bundles[arm], "sphipc_cpu", out, preview=False, timeout_s=900)
        print(result, read_json(result/"summary.json")["status"], flush=True)


def break_interval(spans, gap_mm):
    """Bound the final loss, keeping absent and still-spanning episodes distinct."""
    rows = np.flatnonzero(spans)
    if not len(rows):
        return "absent", None
    last = int(rows[-1])
    if last == len(spans)-1:
        return "spanning", None
    return "lost", [float(gap_mm[last]), float(gap_mm[last+1])]


def read_motion(run, bundles):
    """Validate a prescribed opening or full cycle against the current IR."""
    case = validate(run/"case_bundle")
    meta, audit = read_json(run/"run_meta.json"), read_json(run/"audit.json")
    arm = case["arm_id"]
    if (case != validate(bundles[arm]) or meta["status"] != "completed"
            or meta["case_sha256"] != fingerprint(case) or meta["solver"] != "sphipc_cpu"
            or audit.get("passed") is not True or audit.get("mass_budget_passed") is not True
            or any(audit.get(k) != 0 for k in ("fluid_solid_ccd_hits", "solid_solid_ccd_hits",
                                               "tet_inversion_failures"))):
        raise ValueError(f"Expected a current and independently audited pull in {run}")
    tr = Trajectory(run/"standard_trajectory")
    arrays = load_arrays(run/"case_bundle", case)
    for key, field in (("x_initial", "x"), ("v_initial", "v"), ("mass", "mass"),
                       ("body_id", "body_id"), ("surface", "tri"), ("tets", "tet")):
        data = tr.data[field][0] if field in ("x", "v") else tr.data[field]
        if not np.array_equal(data, arrays[key]):
            raise ValueError(f"Different {key} in {run}")
    hold = case["stages"][0]
    steps = sum(stage_steps(s) for s in case["stages"])
    if (len(tr.outer) != steps+1 or tr.outer[-1] != len(tr.t)-1
            or not np.allclose(tr.t[tr.outer], np.arange(steps+1)*hold["dt_s"], atol=1e-12, rtol=0)):
        raise ValueError(f"Incomplete opening clock in {run}")
    tips = []
    for g in case["groups"][1:]:
        ids = slice(g["start"], g["start"]+g["count"])
        displacement = np.zeros((len(tr.t), 3))
        start = 0.
        for stage in case["stages"]:
            for law in stage.get("prescribed_supports", []):
                if law["body"] == g["name"]:
                    duration = np.clip(tr.t-start, 0., stage["duration_s"])
                    displacement += duration[:, None]*law["velocity"]
            start += stage["duration_s"]
        x = tr.data["x"][:, ids]
        if not np.allclose(x, x[0]+displacement[:, None, :], atol=1e-12, rtol=0):
            raise ValueError(f"Incorrect prescribed motion in {run}")
        tips.append((np.max if g["name"] == "left" else np.min)(x[:, :, 0], axis=1))
    gap = (tips[1]-tips[0])*1e3
    f = tr.data["wall_force_N"]
    pull_mN = 500*(f[:, 1, 0]-f[:, 2, 0])
    if not np.isfinite(pull_mN[1:]).all():
        raise ValueError(f"Missing wall forces in {run}")
    return case, meta, audit, tr, gap, pull_mN


def inspect(run, bundles):
    case, meta, audit, tr, gap, pull_mN = read_motion(run, bundles)
    arm = case["arm_id"]
    hold, pull = case["stages"]
    first = tr.outer[stage_steps(hold)]
    end = hold["duration_s"]
    probe = Probe(ball_collision, dict(bodies=["left", "right"], impact_speed_m_s=0.), case, tr, run)
    samples = []
    for j in range(first, len(tr.t)):
        frame = replace(tr.frame(j), v=None)  # prescribed motion has no restitution
        span = probe.sample(j, frame)["film_bridge"]
        count = components(frame.x[:tr.nf], probe.dx)[0]
        samples.append((arm, tr.t[j], gap[j], pull_mN[j], int(span), int(count)))
    spans = np.array([row[4] for row in samples], dtype=bool)
    status, bracket = break_interval(spans, gap[first:])
    after = int(np.flatnonzero(spans)[-1])+1 if bracket else None
    tail = tr.outer[(tr.t[tr.outer] > .75*end+1e-12) & (tr.t[tr.outer] <= end+1e-12)]
    result = dict(arm=arm, run_id=run.name, case_sha256=meta["case_sha256"], hashes=case["hashes"],
                  executable_sha256=meta["solver_version"]["executable_sha256"],
                  accepted_segments=len(tr.t)-1, min_segment_det_F=audit["min_segment_det_F"],
                  dt_s=pull["dt_s"], relative_speed_m_s=2*pull["prescribed_supports"][1]["velocity"][0],
                  hold_mean_mN=float(pull_mN[tail].mean()), spanning_at_release=bool(spans[0]),
                  switches=int(np.count_nonzero(np.diff(spans))), status=status, loss_gap_mm=bracket,
                  components_after_loss=samples[after][5] if after else None,
                  work_uJ=float(pull_mN[first+1:] @ np.diff(gap[first:])))
    return result, samples


def report(paths, runs, out):
    with tempfile.TemporaryDirectory() as tmp:
        bundles = prepare(paths, Path(tmp))
        records = [inspect(r, bundles) for r in runs]
        if (sorted(row["arm"] for row, _ in records) != sorted(bundles)
                or len({row["executable_sha256"] for row, _ in records}) != 1):
            raise ValueError("Need one complete set at the same solver version")
        case = validate(bundles["wet"])
        arrays = load_arrays(bundles["wet"], case, mmap=False)
        p = case["physics"]
        body = case["groups"][1]
        radius = np.ptp(arrays["x_initial"][body["start"]:body["start"]+body["count"], 0])/2
        v = arrays["mass"][:case["counts"]["liquid_slots"]].sum()/p["rho0"]/radius**3
        theta = np.deg2rad(p["equilibrium_angles"][0])
    out.mkdir(parents=True, exist_ok=True)
    records.sort(key=lambda row: list(bundles).index(row[0]["arm"]))
    fold = float(1e3*radius*YoungLaplace(v, theta).fold.gap)
    limit = float(1e3*radius*rupture(v, theta))
    save_json(out/"pull.json", dict(young_laplace_fold_mm=fold, willett_rupture_mm=limit,
                                    runs=[r for r, _ in records]))
    with (out/"pull.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["arm", "t_s", "gap_mm", "inward_mN", "film_bridge", "components"])
        for _, samples in records:
            writer.writerows(samples)
    plot(records, fold, limit, out)


def plot(records, fold, limit, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = {"wet": ("30°", "#00776c"), "neutral": ("90°", "#3363b4"),
              "zero_gamma": ("Zero tension", "#928582"), "slower": ("30°, half speed", "#b53d64"),
              "half_dt": ("30°, half step", "#a65b06")}
    fig, (loads, spans) = plt.subplots(1, 2, figsize=(11.6, 3.75))
    fig.subplots_adjust(left=.065, right=.985, bottom=.17, top=.78, wspace=.40)
    for ax, name in ((loads, "Inward force (mN)"), (spans, "Connected liquid across the gap")):
        ax.set_title(name, loc="left", weight="bold", fontsize=12, color="#172f45", pad=12)
        ax.set_xlim(.84, 3.28)
        ax.set_xlabel("Surface gap (mm)")
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="x", color="#dfe7eb", lw=.65)
        ax.tick_params(colors="#52697a", length=0, labelsize=9, pad=6)
    loads.axhline(0, color="#52697a", lw=.7)
    for i, (row, samples) in enumerate(records):
        label, color = labels[row["arm"]]
        gap, force, connected = np.array([s[2:5] for s in samples]).T
        loads.plot(gap, force, color=color, lw=1.4, label=label)
        spans.plot(gap, np.full_like(gap, -i), color="#dae3e8", lw=2)
        spans.scatter(gap[connected > 0], np.full(int(connected.sum()), -i), c=color, s=22, lw=0, zorder=3)
    spans.set_yticks(-np.arange(len(records)), [labels[r["arm"]][0] for r, _ in records])
    spans.set_ylim(-len(records)+.45, 1.1)
    for x in (fold, limit):
        spans.axvline(x, ls="--", lw=1., color="#52697a")
    spans.text(limit+.05, .68, "Static references at 30°", fontsize=9, color="#52697a")
    fig.legend(*loads.get_legend_handles_labels(), frameon=False, loc="upper center", ncol=len(records))
    fig.savefig(out/"pull.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--arms", nargs="+", choices=["wet", *VARIED], default=["wet", *VARIED])
    p.add_argument("--verify-only", action="store_true")
    p.add_argument("--report", nargs="+", type=Path, help="Read completed run directories instead of solving")
    args = p.parse_args()
    if args.report:
        report(Paths(), args.report, args.out)
    else:
        run(Paths(), args.out, args.arms, args.verify_only)
