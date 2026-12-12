"""Compare the same stationary solid pose before and after a wet separation cycle."""
import argparse
import csv
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from sphbench.io import Paths, save_json, sha256
from sphbench.ir import load_arrays, validate, verify_controls, write_bundle
from sphbench.runner import run_id, execute
from sphbench.probes import Probe, components
from sphbench.probes_group3 import ball_collision

from bridge_models import fitted_forces, rupture, YoungLaplace
from hold import prepare as prepare_hold
from pull import read_motion


MOTION = [f"stages.{s}.prescribed_supports.{body}.velocity.0" for s in (1, 2) for body in (0, 1)]
VARIED = dict(stationary=MOTION, short=MOTION, zero_gamma=["physics.surface_tension"],
              half_dt=[f"stages.{i}.dt_s" for i in range(4)]+["stages.3.duration_s"])
ARMS = ("wet", *VARIED)
END = .140  # common window, including 20 ms back at the starting pose


def prepare(paths, out):
    hold = prepare_hold(paths, out/"hold", 4)
    source = validate(hold)
    arrays = load_arrays(hold, source)
    bundles = {}
    for arm in ARMS:
        case = deepcopy(source)
        case.update(case_id="bridge_reference_cycle", arm_id=arm,
                    description="Return to the same sphere gap with or without bridge rupture")
        if arm == "zero_gamma":
            case["physics"]["surface_tension"] = 0.
        rest, = case["stages"]
        if arm == "half_dt":
            rest["dt_s"] /= 2
        # The original 24 ms half-step settle stalled at 21.6 ms. Re-run and
        # audit only the common first 20 ms of that hold for the sensitivity arm.
        speed = {"stationary": 0., "short": .025/6}.get(arm, .025)
        for stage, v in (("open_gap", speed), ("return_gap", -speed)):
            laws = [dict(body=name, kind="translate", velocity=[u, 0., 0.], origin_m=[0., 0., 0.])
                    for name, u in (("left", -v), ("right", v))]
            case["stages"].append(dict(name=stage, dt_s=rest["dt_s"], duration_s=.048,
                                       prescribed_supports=laws))
        case["stages"].append(dict(rest, name="settle", duration_s=.020 if arm == "half_dt" else .024))
        bundles[arm] = write_bundle(out/"bundles"/arm, case, arrays)
    controls = verify_controls(bundles.values(), "wet", VARIED, ["solids_sha256", "initial_liquid_sha256"])
    save_json(out/"controls.json", controls)
    return bundles


def run(paths, root, arms, verify_only):
    out = (root/run_id()).resolve()
    bundles = prepare(paths, out)
    print(out, flush=True)
    if not verify_only:
        for arm in arms:
            print(execute(paths, bundles[arm], "sphipc_cpu", out, preview=False, timeout_s=1800), flush=True)


def observe(run, bundles, *, end_s=END):
    case, meta, audit, tr, gap, force = read_motion(run, bundles)
    arm = case["arm_id"]
    probe = Probe(ball_collision, dict(bodies=["left", "right"], impact_speed_m_s=0.), case, tr, run)
    stop = np.searchsorted(tr.t, end_s+1e-12)
    if abs(tr.t[stop-1]-end_s) > 1e-12:
        raise ValueError("Missing final pose")
    spans, counts = [], []
    for i in range(stop):
        f = replace(tr.frame(i), v=None)
        spans.append(int(probe.sample(i, f)["film_bridge"]))
        groups, labels = components(f.x[:tr.nf], probe.dx)
        counts.append(groups)
    record = dict(arm=arm, run_id=run.name, case_sha256=meta["case_sha256"], hashes=case["hashes"],
                  executable_sha256=meta["solver_version"]["executable_sha256"], segments=len(tr.t)-1,
                  min_segment_det_F=audit["min_segment_det_F"], max_gap_mm=float(gap.max()),
                  audited_end_s=float(tr.t[-1]), dt_s=case["stages"][0]["dt_s"],
                  final_cluster_sizes=sorted(np.bincount(labels).tolist()), switches=int(np.count_nonzero(np.diff(spans))))
    for tag, end in (("before", .024), ("after", end_s)):
        tail = tr.outer[(tr.t[tr.outer] > end-.006+1e-12) & (tr.t[tr.outer] <= end+1e-12)]
        if not len(tail) or not np.allclose(tr.data["x"][tail, tr.nf:], tr.frame(0).x[tr.nf:], atol=1e-12, rtol=0):
            raise ValueError(f"Unmatched solid geometry at rest in {run}")
        record[tag] = dict(mean_mN=float(force[tail].mean()), std_mN=float(force[tail].std()),
                           spanning_fraction=float(np.mean(np.asarray(spans)[tail])))
    return record, tr, np.column_stack((tr.t[:stop], gap[:stop], force[:stop], spans, counts))


def rupture_latch(gaps, limit):
    """An initially intact metered bridge is lost above the limit. No new contact in this protocol."""
    if np.min(gaps) <= 0:
        raise ValueError("Recontact would require a formation rule")
    return np.maximum.accumulate(gaps) <= limit


def reference(paths, wet, out):
    from sphbench_sticky.adapter import StickyIPC
    record, tr, data = wet
    case = validate(tr.path.parent/"case_bundle")
    p = case["physics"]
    arrays = load_arrays(tr.path.parent/"case_bundle", case)
    left = case["groups"][1]
    radius = np.ptp(arrays["x_initial"][tr.nf:tr.nf+left["count"], 0])/2
    theta = np.deg2rad(p["equilibrium_angles"][0])
    vol = arrays["mass"][:tr.nf].sum()/p["rho0"]/radius**3
    scale = 2*np.pi*radius*p["surface_tension"]*1e3
    limit_mm = float(rupture(vol, theta)*radius*1e3)
    yl = YoungLaplace(vol, theta)
    # Sample actual undeformed surfaces on opening. Add the returned pose as a direct control.
    ids = [int(np.argmin(abs(tr.t-t))) for t in np.linspace(.024, .072, 25)]+[len(data)-1]
    radii = 2*p["dhat"]*np.array([1., 4., 8., 20., 32.])
    worker = StickyIPC(paths)
    version = worker.check_available()
    script = Path(__file__).parents[1]/"sticky_ipc"/"traction.py"
    with tempfile.TemporaryDirectory() as tmp:
        src, dst = Path(tmp)/"poses.npz", Path(tmp)/"forces.npy"
        np.savez(src, faces=tr.data["tri"]-tr.nf, rest=tr.data["x_ref"][tr.nf:],
                 groups=tr.data["body_id"][tr.nf:], xyz=tr.data["x"][ids, tr.nf:],
                 radii=radii, young=arrays["tet_young"].min())
        subprocess.run([str(worker.python), "-I", str(script), str(src), str(dst)], check=True, timeout=300)
        forces = np.load(dst)*1e3
    np.testing.assert_allclose(forces[0], forces[-1], rtol=1e-7, atol=1e-7)
    # At fixed geometry normal adhesion is linear in epsilon. Fit the initial hold only.
    fitted = np.divide(record["before"]["mean_mN"], forces[0], out=np.zeros_like(forces[0]), where=forces[0]>0)
    if fitted[-1, 0] <= 0:
        raise ValueError("Cannot fit an attractive normal force at the longest IPC range")
    with (out/"cycle_sticky.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["time_s", "gap_mm", "adhesion_set", "range_mm", "unit_mN", "eps_c", "fitted_mN"])
        for i, index in enumerate(ids):
            for j, da in enumerate(radii):
                for k, name in enumerate(("ipc", "improved")):
                    eps = fitted[j, k] or None
                    writer.writerow([*data[index, :2], name, da*1e3, forces[i, j, k], eps,
                                     eps*forces[i, j, k] if eps else None])
    d0 = data[0, 1]/(1e3*radius)
    w, b = fitted_forces(vol, theta, d0)
    return dict(willett_limit_mm=limit_mm, initial_willett_mN=float(scale*w), initial_bagheri_mN=float(scale*b),
                sticky_range_mm=float(1e3*radii[-1]), sticky_eps_c=float(fitted[-1, 0]),
                sticky_return_mN=float(fitted[-1, 0]*forces[-1, -1, 0]),
                initial_yl_mN=float(scale*yl.at_gap(d0).force), ipc_sha256=version["executable_sha256"],
                traction_sha256=sha256(script), radius_mm=float(radius*1e3), volume_ratio=float(vol),
                theta_rad=float(theta), scale_mN=float(scale))


def plot(results, refs, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    fig = plt.figure(figsize=(11.6, 5.6), layout="constrained")
    grid = fig.add_gridspec(2, 6, height_ratios=[1.08, 1])
    teal, red, blue, ink = "#00776c", "#b53d64", "#3363b4", "#172f45"
    poses = [("wet", .024, "Before opening"), ("short", END, "Short excursion"),
             ("wet", END, "Long excursion")]
    model = []
    for j, (key, t, label) in enumerate(poses):
        ax = fig.add_subplot(grid[0, 2*j:2*j+2])
        rec, tr, data = results[key]
        i = np.argmin(abs(data[:, 0]-t))
        connected = rupture_latch(data[:i+1, 1], refs["willett_limit_mm"])[-1]
        model.append(refs["initial_willett_mN"] if connected else 0.)
        xy = tr.frame(i).x[:, :2]*1e3
        ax.add_collection(PolyCollection(xy[tr.data["tri"]], color="#e9ac5e", linewidths=.2))
        ax.scatter(*xy[:tr.nf].T, s=43, alpha=.56, color="#2588bb", edgecolor="white", linewidth=.4)
        ax.set(xlim=(-2.15, 2.15), ylim=(-1.50, 1.50), aspect="equal")
        value = rec["before" if not j else "after"]["mean_mN"]
        ax.set_title(f"{label}    {abs(value):.3f} mN", fontsize=11, color=ink, weight="bold")
        ax.axis("off")
    ax, bar = fig.add_subplot(grid[1, :3]), fig.add_subplot(grid[1, 3:])
    for a in (ax, bar):
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(length=0, labelsize=9, colors=ink, pad=5)
        a.set_axisbelow(True)
        a.grid(axis="y", color="#dfe7eb", lw=.7)
    for arm, label, color in (("short", "Short", teal), ("wet", "Long", red)):
        data = results[arm][2]
        ax.plot(1e3*data[:, 0], data[:, 1], lw=2, label=label, color=color)
    ax.axhline(refs["willett_limit_mm"], ls=":", color=ink, label="Willett limit")
    ax.set(xlabel="Time (ms)", ylabel="Gap (mm)", xlim=(0, END*1e3), ylim=(.6, 3.6))
    ax.legend(loc="upper left", frameon=False, fontsize=8)
    wet = results["wet"][0]
    solid = wet["before"]["mean_mN"]
    obs = [solid, results["short"][0]["after"]["mean_mN"], wet["after"]["mean_mN"]]
    x = np.arange(3)
    bar.bar(x-.24, obs, width=.23, color=teal, label="Resolved liquid")
    bar.bar(x, [solid]+[refs["sticky_return_mN"]]*2, width=.23, color="#cb8636", label="Fitted Sticky")
    bar.bar(x+.24, model, width=.23, color=blue, label="Willett + rupture")
    bar.set_xticks(x, ["Before", "Short return", "Long return"])
    bar.set(ylabel="Inward force (mN)", ylim=(0, .275), xlabel="Same solid pose at rest   /   0.86 mm")
    bar.legend(loc="upper center", ncol=3, frameon=False, fontsize=8)
    fig.savefig(out/"cycle.png", dpi=165)
    plt.close(fig)


def report(paths, runs, out, *, video=False):
    with tempfile.TemporaryDirectory() as tmp:
        bundles = prepare(paths, Path(tmp))
        records = [observe(r, bundles) for r in runs]
    results = {r[0]["arm"]: r for r in records}
    if (set(results) != set(ARMS) or len(runs) != len(ARMS)
            or len({r[0]["executable_sha256"] for r in records}) != 1):
        raise ValueError("Expected all five distinct cycle runs at one solver version")
    out.mkdir(parents=True, exist_ok=True)
    refs = reference(paths, results["wet"], out)
    save_json(out/"cycle.json", dict(references=refs, end_s=END, runs=[results[k][0] for k in ARMS]))
    with (out/"cycle.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["arm", "t_s", "gap_mm", "inward_mN", "bridge", "components", "willett_mN", "bagheri_mN"])
        for arm in ARMS:
            _, _, data = results[arm]
            intact = rupture_latch(data[:, 1], refs["willett_limit_mm"])
            for i, (t, gap, force, bridge, count) in enumerate(data):
                model = (None, None)
                if arm != "zero_gamma":
                    model = (0., 0.)
                    if intact[i]:
                        model = np.multiply(refs["scale_mN"], fitted_forces(
                            refs["volume_ratio"], refs["theta_rad"], gap/refs["radius_mm"]))
                writer.writerow([arm, t, gap, force if i else None, int(bridge), int(count), *model])
    plot(results, refs, out)
    if video:
        from sphbench.visuals import render
        render([results[k][1].path.parent for k in ("stationary", "short", "wet")],
               out/"video", comparison=True, fixed_bounds=True)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--arms", nargs="+", choices=ARMS, default=ARMS)
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--report", nargs="+", type=Path, help="Replay completed cycles and fit static adhesion")
    parser.add_argument("--video", action="store_true", help="Render both excursions and the static control")
    args = parser.parse_args()
    if args.report:
        report(Paths(), args.report, args.out, video=args.video)
    else:
        run(Paths(), args.out, args.arms, args.verify_only)
