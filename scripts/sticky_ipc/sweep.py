"""Materialize and verify a dry P1 adhesion sweep without modifying the shared case."""
import argparse
import math
from pathlib import Path

from sphbench.adapters.native import Native
from sphbench.io import Paths, read_json, save_json
from sphbench.ir import build, load_arrays, validate, verify_controls, write_bundle
from sphbench.runner import execute, run_id, RunFailure
from sphbench.visuals import compare

CASE = "g3_wet_soft_balls_collision"
SOLVER = "sticky_ipc"


def prepare(paths, out, resolution, strengths, window_s, half_dt, *, range_factor=1.,
            newton_tol=None, adhesion_set=None, between_bodies=False):
    if not math.isfinite(range_factor) or range_factor <= 0:
        raise ValueError("Require a finite positive range factor")
    if newton_tol is not None and (not math.isfinite(newton_tol) or newton_tol <= 0):
        raise ValueError("Require a finite positive Newton tolerance")
    source = build(paths, CASE, "dry", resolution, out/"source_dry", window_s)
    m = validate(source)
    arrays = load_arrays(source, m)
    if half_dt:
        m["stages"][0]["dt_s"] /= 2
    m["probes"] = dict(sticky_balls=m["probes"]["ball_collision"])
    dhat = m["physics"]["dhat"]*range_factor
    bundles = {}
    for value in strengths:
        arm = "eps_"+str(value).replace(".", "p")
        if arm in bundles or not math.isfinite(value) or value < 0:
            raise ValueError("Choose distinct nonnegative epsilon_c values")
        opts = dict(eps_c=value, dhat_p=dhat, dhat_a=2*dhat)
        if newton_tol is not None:
            opts["newton_tol"] = newton_tol
        if adhesion_set is not None:
            opts["adhesion_set"] = adhesion_set
        if between_bodies:
            opts["between_bodies"] = True
        m.update(arm_id=arm, external_baselines=dict(ipctk=dict(sticky_ipc=opts)))
        bundles[arm] = write_bundle(out/"bundles"/arm, m, arrays)
    spec = dict(suite_id="sticky_balls", case_id=CASE, resolution=resolution,
                solvers=[SOLVER], arms=list(bundles), baseline_arm=next(iter(bundles)),
                varied_fields=["external_baselines.ipctk.sticky_ipc.eps_c"], expected_invariants=["solids_sha256"])
    controls = verify_controls(bundles.values(), spec["baseline_arm"], spec["varied_fields"], spec["expected_invariants"])
    record = dict(status="verified", definition=spec, controls=controls, solvers=spec["solvers"], runs=[],
                  validation_window_s=window_s, half_dt=half_dt, solver_versions={})
    save_json(out/"suite_manifest.json", record)
    return record, bundles


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--resolution", choices=["base", "standard", "fine"], default="base")
    p.add_argument("--eps", type=float, nargs="+", default=[0., .01, .025, .05])
    p.add_argument("--window-s", type=float)
    p.add_argument("--half-dt", action="store_true", help="halve the step in every arm")
    p.add_argument("--range-factor", type=float, default=1., help="scale dp and da together, keeping the barrier fixed")
    p.add_argument("--newton-tol", type=float, help="override only the external solver correction tolerance in m/s")
    p.add_argument("--adhesion-set", choices=("improved", "ipc"), help="IPC Toolkit adhesion stencil assembly")
    p.add_argument("--between-bodies", action="store_true", help="exclude intra-body attraction, keep all CCD and barriers")
    p.add_argument("--verify-only", action="store_true")
    p.add_argument("--no-compare", action="store_true")
    p.add_argument("--timeout-s", type=float)
    p.add_argument("--runs-root", type=Path)
    args = p.parse_args()
    paths = Paths()
    out = ((args.runs_root or paths.runs/"sticky_balls")/run_id()).resolve()
    print(out, flush=True)
    record, bundles = prepare(paths, out, args.resolution, args.eps, args.window_s, args.half_dt,
                              range_factor=args.range_factor, newton_tol=args.newton_tol,
                              adhesion_set=args.adhesion_set, between_bodies=args.between_bodies)
    manifest = out/"suite_manifest.json"
    if args.verify_only:
        native = Native(paths, "cpu")
        record["preflight"] = {arm: native.prepare_input(b, out/"preflight"/arm)["passed"]
                               if native.exe.is_file() else None for arm, b in bundles.items()}
        save_json(manifest, record)
        return
    record["status"] = "running"
    try:
        for arm, bundle in bundles.items():
            print(arm, flush=True)
            try:
                run = execute(paths, bundle, SOLVER, out, preview=False, timeout_s=args.timeout_s)
                status = "completed"
            except RunFailure as exc:
                if exc.phase != "solve":
                    raise
                run, status = exc.run, exc.status
                print(exc, flush=True)
            record["runs"].append(dict(arm=arm, solver=SOLVER, status=status, path=run.relative_to(out).as_posix()))
            version = read_json(run/"run_meta.json")["solver_version"]
            if record["solver_versions"].setdefault(SOLVER, version) != version:
                raise RuntimeError("IPC Toolkit runtime changed during sweep")
            save_json(manifest, record)
        if any(row["status"] != "completed" for row in record["runs"]):
            raise RuntimeError("Incomplete sweep. See individual summaries in "+str(out))
        if not args.no_compare:
            compare(out)
        record["status"] = "completed"
    except Exception as exc:
        record.update(status="partial" if any(row["status"] == "partial" for row in record["runs"]) else "failed",
                      reason=str(exc))
        raise
    finally:
        save_json(manifest, record)


if __name__ == "__main__":
    main()
