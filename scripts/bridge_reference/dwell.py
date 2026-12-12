"""Move 24 ms of rest from the returned pose to the widest pose of a bridge cycle."""
import argparse
import csv
from copy import deepcopy
from pathlib import Path
import tempfile

import numpy as np

from sphbench.io import Paths, fingerprint, read_json, save_json
from sphbench.ir import load_arrays, validate, verify_controls, write_bundle
from sphbench.runner import execute, run_id

import cycle


END = .108
PAUSES = {"brief": .0004, "held": .0244}


def prepare(paths, out, peak_um, half_dt=False):
    if not 860 < peak_um <= 1850 or peak_um % 10:
        raise ValueError("Need a resolvable peak and at least 20 ms of rest after both returns")
    source = cycle.prepare(paths, out/"source")["wet"]
    initial = validate(source)
    arrays = load_arrays(source, initial)
    bundles = {}
    for arm, pause in PAUSES.items():
        case = deepcopy(initial)
        case.update(case_id="bridge_reference_dwell", arm_id=arm,
                    description="Equal peak gap, stroke speed and elapsed time with two dwell times")
        rest, opening, closing, settle = case["stages"]
        speed = 2*opening["prescribed_supports"][1]["velocity"][0]
        travel = (peak_um-860)*1e-6/speed
        opening["duration_s"] = closing["duration_s"] = travel
        case["stages"].insert(2, dict(rest, name="dwell", duration_s=pause))
        settle["duration_s"] = END-rest["duration_s"]-2*travel-pause
        if half_dt:
            for s in case["stages"]:
                s["dt_s"] /= 2
        bundles[arm] = write_bundle(out/"bundles"/arm, case, arrays)
    checks = verify_controls(bundles.values(), "brief", ["stages.2.duration_s", "stages.4.duration_s"],
                             ["solids_sha256", "initial_liquid_sha256"])
    save_json(out/"controls.json", checks)
    return bundles


def inspect(paths, runs):
    """Rebuild each protocol, retain stopped runs and verify the common opening before pairing."""
    pairs, rows, versions = {}, [], set()
    with tempfile.TemporaryDirectory() as tmp:
        generated = {}
        for run in sorted(runs):
            case = validate(run/"case_bundle")
            meta, rec = read_json(run/"run_meta.json"), read_json(run/"summary.json")
            arm = case["arm_id"]
            dt = case["stages"][0]["dt_s"]
            peak = 860+round(50000*case["stages"][1]["duration_s"])
            key = peak, dt
            if key not in generated:
                generated[key] = prepare(paths, Path(tmp)/f"{peak}_{dt}", peak, dt < .0002)
            bundles = generated[key]
            if (case != validate(bundles[arm]) or meta["case_sha256"] != fingerprint(case)
                    or meta["status"] != rec["status"] or meta["solver"] != "sphipc_cpu"):
                raise ValueError(f"Unmatched dwell protocol in {run}")
            versions.add(meta["solver_version"]["executable_sha256"])
            row = dict(peak_um=peak, dt_s=dt, arm=arm, dwell_s=PAUSES[arm], run_id=run.name,
                       status=rec["status"], final_time_s=rec["final_time_s"], case_sha256=meta["case_sha256"])
            if rec["status"] == "partial" and rec["failure_phase"] == "solve":
                row.update(failure_phase="solve")
            else:
                record, tr, data = cycle.observe(run, bundles, end_s=END)
                row.update(record)
                losses = np.flatnonzero(np.diff(data[:, 3]) < 0)
                row["loss_brackets_s"] = [data[i:i+2, 0].tolist() for i in losses]
                # Compare equal amounts of relaxation in addition to the common final clock.
                return_s = END-case["stages"][-1]["duration_s"]
                sample = data[tr.outer]
                tail = sample[(sample[:, 0] > return_s+.014+1e-12) & (sample[:, 0] <= return_s+.020+1e-12)]
                row["return_s"] = return_s
                row["mean_14_20ms_after_return_mN"] = float(np.mean(tail[:, 2]))
                group = pairs.setdefault(key, {})
                if arm in group:
                    raise ValueError("Duplicate completed dwell arm")
                group[arm] = (tr, data)
            rows.append(row)
    if len(versions) != 1 or not pairs:
        raise ValueError("Expected audited cycles from one executable")
    for (peak, dt), group in pairs.items():
        if set(group) != set(PAUSES):
            continue
        (a, _), (b, _) = group["brief"], group["held"]
        n = round((.024+(peak-860)/50000+PAUSES["brief"])/dt)+1
        np.testing.assert_array_equal(a.data["x"][a.outer[:n]], b.data["x"][b.outer[:n]])
        np.testing.assert_allclose(a.frame(-1).x[a.nf:], b.frame(-1).x[b.nf:], rtol=0., atol=1e-12)
    return pairs, rows


def report(paths, runs, out, reference):
    pairs, rows = inspect(paths, runs)
    cal = read_json(reference)
    base = next(r for r in cal["runs"] if r["arm"] == "wet")
    refs = cal["references"]
    done = [r for r in rows if r["status"] == "completed"]
    if any(r["hashes"] != base["hashes"] or r["executable_sha256"] != base["executable_sha256"]
           or (r["dt_s"] == base["dt_s"] and not np.isclose(r["before"]["mean_mN"],
               base["before"]["mean_mN"], rtol=1e-8)) for r in done):
        raise ValueError("Static IPC reference does not match the initial bridge")
    out.mkdir(parents=True, exist_ok=True)
    with (out/"dwell.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["run_id", "peak_um", "dt_s", "arm", "t_s", "gap_mm", "inward_mN", "spans",
                         "components", "willett_latch"])
        for row in done:
            peak, dt, arm = row["peak_um"], row["dt_s"], row["arm"]
            tr, data = pairs[peak, dt][arm]
            intact = cycle.rupture_latch(data[:, 1], refs["willett_limit_mm"])
            row["paired"] = len(pairs[peak, dt]) == 2
            for i in tr.outer:
                t, d, force, spans, count = data[i]
                writer.writerow([row["run_id"], peak, dt, arm, t, d, force if i else None,
                                 int(spans), int(count), int(intact[i])])
    save_json(out/"dwell.json", dict(end_s=END, references=refs, runs=rows))
    main = pairs.get((1700, .0002), {})
    if len(main) == 2:
        plot(main, done, refs, out)


def plot(main, done, refs, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(12.8, 3.65), layout="constrained")
    gap, force, sweep = axes
    for ax, label, unit in zip(axes, ("Prescribed gap", "While the spheres stay still", "After both returns"),
                               ("Gap (mm)", "Inward force (mN)", "Inward force (mN)")):
        ax.set_title(label, loc="left", color="#102c40", fontsize=12, weight="bold")
        ax.set_ylabel(unit)
        ax.grid(axis="y", color="#dbe4e9", lw=.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=0, labelsize=9)
    for arm, color in zip(PAUSES, ("#006f99", "#96486b")):
        tr, data = main[arm]
        gap.plot(data[:, 0]*1e3, data[:, 1], color=color, lw=2, label=f"{PAUSES[arm]*1e3:g} ms pause")
        if arm == "held":
            ids = (data[:, 0] > .0408+1e-12) & (data[:, 0] <= .0652+1e-12)
            force.plot(data[ids, 0]*1e3, data[ids, 2], color=color, lw=1.5)
            end = next(i for i in np.flatnonzero(ids) if not data[i, 3])
            loss = data[end, 0]*1e3
            force.axvline(loss, color=color, ls=":", lw=1.2)
            force.text(loss+.8, .065, "Bridge lost", color=color, fontsize=9)
        for step, marker in ((.0002, "o"), (.0001, "x")):
            points = [(r["peak_um"]*.001, r["after"]["mean_mN"]) for r in done
                      if r["arm"] == arm and r["dt_s"] == step and r["paired"]]
            if points:
                sweep.scatter(*zip(*points), marker=marker, color=color, s=47,
                              facecolors="none" if marker == "o" else color)
    gap.set(xlim=(20, 108), ylim=(.80, 1.93), xlabel="Time (ms)")
    gap.legend(fontsize=8, frameon=False, ncol=2, loc="upper left")
    force.set(xlim=(40.8, 65.2), xlabel="Time (ms)")
    sweep.axhline(refs["sticky_return_mN"], color="#a64e15", lw=1.3, ls="--")
    sweep.text(1.74, .218, "Fitted Sticky IPC", ha="right", color="#a64e15", fontsize=9)
    sweep.set(xlim=(1.54, 1.76), ylim=(-.02, .25), xticks=[1.56, 1.66, 1.70, 1.74], xlabel="Peak gap (mm)")
    fig.savefig(out/"dwell.png", dpi=165)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--peak-um", type=int, default=1700)
    p.add_argument("--half-dt", action="store_true")
    p.add_argument("--arms", nargs="+", choices=PAUSES, default=tuple(PAUSES))
    p.add_argument("--verify-only", action="store_true")
    p.add_argument("--report", type=Path, nargs="+", help="Replay archived dwell runs")
    p.add_argument("--reference", type=Path, default=Path("docs/reports/baseline_bridge_reference/cycle.json"))
    args = p.parse_args()
    paths = Paths()
    if args.report:
        report(paths, args.report, args.out, args.reference)
        return
    root = (args.out/run_id()).resolve()
    bundles = prepare(paths, root, args.peak_um, args.half_dt)
    print(root, flush=True)
    if not args.verify_only:
        for arm in args.arms:
            print(execute(paths, bundles[arm], "sphipc_cpu", root, preview=False, timeout_s=1800), flush=True)


if __name__ == "__main__":
    main()
