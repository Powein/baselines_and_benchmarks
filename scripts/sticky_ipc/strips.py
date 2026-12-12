"""Transfer a sphere adhesion setting to the dry arm of the registered clamped-strip case."""
import argparse
import csv
from pathlib import Path
import tempfile

import numpy as np

from sphbench.io import Paths, csv_rows, read_json, save_json, fingerprint
from sphbench.ir import build, load_arrays, validate, write_bundle
from sphbench.runner import execute
from sphbench.trajectory import Trajectory

if __package__:
    from .match import sticky_settings
else:
    from match import sticky_settings


CASE = "g3_elastocapillary_clumping"


def prepare(paths, target, source, duration, eps=None):
    sphere = validate(source/"case_bundle")
    meta = read_json(source/"run_meta.json")
    if (sphere["case_id"] != "g3_wet_soft_balls_collision" or meta["solver"] != "sticky_ipc"
            or meta["case_sha256"] != fingerprint(sphere) or sphere["resolution"] != "standard"):
        raise ValueError("Expected a standard dry sphere sweep input")
    opts = sphere["external_baselines"]["ipctk"]["sticky_ipc"]
    if not opts.get("between_bodies"):
        raise ValueError("Transfer requires inter-body adhesion")
    if eps is not None:
        opts = dict(opts, eps_c=eps)
    with tempfile.TemporaryDirectory() as tmp:
        dry = build(paths, CASE, "dry", "base", Path(tmp)/"source", duration)
        case = validate(dry)
        arrays = load_arrays(dry, case, mmap=False)
    # A free-fall velocity increment is only 0.003924 m/s on this case.
    # Use a common tighter solver tolerance, keeping both adhesion lengths in SI.
    case["external_baselines"] = dict(ipctk=dict(sticky_ipc=dict(opts, newton_tol=.0001)))
    return write_bundle(target, case, arrays)


def simulate(paths, out, source, duration, eps=None):
    with tempfile.TemporaryDirectory() as tmp:
        bundle = prepare(paths, Path(tmp)/"bundle", source, duration, eps)
        run = execute(paths, bundle, "sticky_ipc", out, preview=False, timeout_s=1200)
    save_json(run/"transfer.json", dict(sphere_run_id=source.name, override_eps_c=eps,
              sphere_case_sha256=read_json(source/"run_meta.json")["case_sha256"]))
    print(run)


def midspan(tr, frame):
    """Average inward displacement of both mid-length sections, in mm."""
    parts = []
    for name, sign in (("left", 1), ("right", -1)):
        g = next(group for group in tr.info["groups"] if group["name"] == name)
        sl = slice(g["start"], g["start"]+g["count"])
        ref = tr.data["x_ref"][sl]
        center = (ref[:, 1].min()+ref[:, 1].max())/2
        mid = np.isclose(ref[:, 1], center, atol=1e-12, rtol=0)
        if not mid.any():
            raise ValueError("Expected a material section at half length")
        parts.append(sign*(tr.data["x"][tr.outer[frame], sl, 0]-ref[:, 0])[mid].mean())
    return float(np.mean(parts)*1e3)


def observe(run):
    case = validate(run/"case_bundle")
    meta = read_json(run/"run_meta.json")
    solver, arm = meta["solver"], case["arm_id"]
    stage, = case["stages"]
    if (case["case_id"] != CASE or case["resolution"] != "base" or stage["dt_s"] != .0004
            or meta["case_sha256"] != fingerprint(case)):
        raise ValueError(f"Wrong strip input or clock in {run}")
    version = meta["solver_version"]
    row = dict(run_id=run.name, solver=solver, arm=arm, hashes=case["hashes"], status=meta["status"],
               case_sha256=meta["case_sha256"], executable_sha256=version["executable_sha256"],
               worker_sha256=version.get("worker_sha256"))
    if solver == "sticky_ipc":
        row.update(sticky_settings(case, read_json(run/"native_raw/driver.json")))
        if not row["between_bodies"] or arm != "dry" or row["newton_tol"] != .0001:
            raise ValueError("Unmatched dry transfer")
        if (run/"transfer.json").is_file():
            row.update(read_json(run/"transfer.json"))
    summary = read_json(run/"summary.json")
    if meta["status"] == "partial" and solver == "sticky_ipc" and summary["failure_phase"] == "solve":
        row.update(final_time_s=summary["final_time_s"], failure_phase="solve")
        return row, None, None
    audit = read_json(run/"audit.json")
    if (meta["status"] != "completed" or summary["status"] != "completed" or not audit["passed"]
            or audit["solid_solid_ccd_hits"] != 0 or audit["tet_inversion_failures"] != 0
            or (solver != "sticky_ipc" and (audit["fluid_solid_ccd_hits"] != 0 or not audit["mass_budget_passed"]))):
        raise ValueError(f"Missing independent replay in {run}")
    tr = Trajectory(run/"standard_trajectory")
    a = load_arrays(run/"case_bundle", case)
    for name, data in (("x_initial", tr.frame(0).x), ("v_initial", tr.frame(0).v),
                       ("tets", tr.data["tet"]), ("surface", tr.data["tri"]), ("mass", tr.data["mass"])):
        if not np.array_equal(a[name], data):
            raise ValueError(f"Unmatched {name} in {run}")
    metrics = list(csv_rows(run/"metrics.csv"))
    t = tr.t[tr.outer]
    if (len(t) < 41 or not np.isclose(t[-1], stage["duration_s"], atol=1e-12, rtol=0)
            or len(metrics) != len(tr.t) or not np.allclose(t, np.arange(len(t))*.0004,
            atol=1e-12, rtol=0) or any(float(r["t_s"]) != tr.t[i] for i, r in enumerate(metrics))):
        raise ValueError(f"Insufficient matched frames in {run}")
    gap = np.array([float(metrics[i]["tip_gap_m"])*1e3 for i in tr.outer[:51]])
    row.update(gap8_mm=gap[20], gap16_mm=gap[40], gap20_mm=gap[50] if len(gap) > 50 else None,
               midspan8_mm=midspan(tr, 20), midspan16_mm=midspan(tr, 40),
               peak_gap_mm=gap[:41].max(), segments=len(tr.t)-1, min_segment_det_F=audit["min_segment_det_F"])
    return row, tr, gap


def select(records):
    if len({r["hashes"]["solids_sha256"] for r, _, _ in records}) != 1:
        raise ValueError("Strip meshes or initial conditions differ")
    wet = [v for v in records if v[0]["solver"] != "sticky_ipc"]
    keys = [("cps_xie23", "no_surface_tension"), ("sphipc_cuda", "no_surface_tension"),
            ("sphipc_cuda", "hydrophilic")]
    if (sorted((r["solver"], r["arm"]) for r, _, _ in wet) != sorted(keys)
            or len({r["hashes"]["initial_liquid_sha256"] for r, _, _ in wet}) != 1):
        raise ValueError("Expected the registered CPS and two native liquid controls")
    controls = [next(v for v in wet if (v[0]["solver"], v[0]["arm"]) == key) for key in keys]
    target = controls[-1][2]
    for row, _, gap in records:
        if gap is not None:
            row["rmse_0_16_mm"] = float(np.sqrt(np.mean((gap[:41]-target[:41])**2)))
    dry = [v for v in records if v[0]["solver"] == "sticky_ipc" and v[2] is not None
           and v[0].get("override_eps_c") is not None]
    if len({(r["executable_sha256"], r["worker_sha256"]) for r, _, _ in dry}) != 1:
        raise ValueError("Need retuned dry strips from a single worker version")
    # Only compare the tip gap at the same 16 ms pose for selection.
    best = min(dry, key=lambda v: (abs(v[2][40]-target[40]), v[0]["dhat_a_m"], v[0]["eps_c"]))
    return controls, best


def report(runs, out, *, video=False):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    records = [observe(r) for r in runs]
    (cps, off, wet), best = select(records)
    out.mkdir(parents=True, exist_ok=True)
    save_json(out/"strips.json", dict(fit_s=.016, selected=best[0]["run_id"], sources=[v[0] for v in records]))
    with (out/"strips.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["run_id", "solver", "arm", "eps_c", "dhat_a_m", "t_s", "tip_gap_mm"])
        for row, tr, gap in records:
            if tr is not None:
                for t, d in zip(tr.t[tr.outer], gap):
                    writer.writerow([row[k] for k in ("run_id", "solver", "arm")]+[
                        row.get("eps_c"), row.get("dhat_a_m"), t, d])
    fig = plt.figure(figsize=(12, 4.2), layout="constrained")
    grid = fig.add_gridspec(1, 5, width_ratios=[4.8, 1.1, 1.1, 1.1, 1.1])
    ax = fig.add_subplot(grid[0, 0])
    ax.set(xlabel="Time (ms)", ylabel="Tip gap (mm)", xlim=(0, 20), ylim=(0, 3.5))
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(color="#dfe7eb", lw=.7)
    ax.set_xticks(np.arange(0, 21, 4))
    for row, tr, gap in records:
        if row["solver"] == "sticky_ipc" and tr is not None:
            ax.plot(tr.t[tr.outer[:len(gap)]]*1e3, gap, lw=1, color="#b2b8bf")
    for v, label, color in ((cps, "CPS", "#576477"), (off, "Zero tension", "#3363b4"),
                            (best, "Sticky", "#a65b06"), (wet, "Wet 30°", "#00776c")):
        _, tr, gap = v
        ax.plot(tr.t[tr.outer[:len(gap)]]*1e3, gap, lw=2, color=color, label=label,
                ls="--" if v is best else "-")
        if v is not wet and v is not best:
            continue
        for j, i in enumerate((20, 40)):
            sub = fig.add_subplot(grid[0, 1+2*j+int(v is wet)])
            xy = tr.frame(tr.outer[i]).x[:, :2]*1e3
            sub.add_collection(PolyCollection(xy[tr.data["tri"]], color="#e9ac5e", linewidths=.2))
            sub.scatter(*xy[:tr.nf].T, color="#2588bb", alpha=.48, s=6)
            sub.set(xlim=(-2.9, 2.9), ylim=(-7, 7), aspect="equal")
            sub.set_title(f"{label}\n{i*.4:g} ms", color=color, weight="bold", fontsize=10)
            sub.axis("off")
    ax.axvline(16, ymax=.90, color="#52697a", ls=":", lw=1)
    ax.legend(ncol=4, loc="upper center", fontsize=8, frameon=False)
    fig.savefig(out/"strips.png", dpi=165)
    plt.close(fig)
    if video:
        from sphbench.visuals import render
        render([v[1].path.parent for v in (cps, best, wet)], out/"video", comparison=True, fixed_bounds=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--source", type=Path)
    inputs.add_argument("--report", nargs="+", type=Path, help="CPS, native controls and Sticky runs")
    parser.add_argument("--eps", type=float, help="Retune strength only, recorded as a separate control")
    parser.add_argument("--window-s", type=float, default=.020)
    parser.add_argument("--video", action="store_true", help="Render the selected comparison with --report")
    args = parser.parse_args()
    if args.report:
        report(args.report, args.out, video=args.video)
    else:
        simulate(Paths(), args.out, args.source, args.window_s, args.eps)
