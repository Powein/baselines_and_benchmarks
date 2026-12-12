"""Fit dry adhesion on 18 ms runs. Only then evaluate independent 60 ms reruns."""
import argparse
import csv
from pathlib import Path

import numpy as np

from sphbench.io import Paths, fingerprint, read_json, save_json

if __package__:
    from .match import check_common, measure_run, sticky_settings
    from .rebound import index, load, summarize, FIT, NATIVE, LATE
else:
    from match import check_common, measure_run, sticky_settings
    from rebound import index, load, summarize, FIT, NATIVE, LATE


FIT_TOL = .01  # Fang et al. sec. 5.6.2. Tighter tolerances are separate checks.


def key(info):
    return tuple(info[k] for k in ("adhesion_set", "dhat_a_m", "eps_c", "newton_tol"))


def version(info):
    return info["executable_sha256"], info["worker_sha256"]


def eligible(row):
    return (row["status"] == "completed" and row["eps_c"] > 0 and row["newton_tol"] == FIT_TOL
            and row["speed_m_s"] > 0 and abs(row["distance_error"]) <= .05)


def choose(rows):
    """Closest opening velocity at a similar distance. Never use post-fit samples."""
    candidates = [r for r in rows if eligible(r)]
    if not candidates:
        raise ValueError("No opening rebound within 5% of target distance")
    return min(candidates, key=lambda r: (abs(r["speed_error"]), abs(r["distance_error"]), key(r)))


def runs(root):
    summaries = sorted(root.glob("**/sticky_ipc/standard/*/summary.json"))
    if not summaries:
        raise ValueError(f"No standard adhesion records under {root}")
    for path in summaries:
        yield path.parent


def trials(paths, roots, target):
    # Slice the native target once. No post-18 ms observation enters the grid.
    clock = target.values[:index(target.values[:, 0], LATE[0])+1, 0]
    _, d, v, _ = target.values[len(clock)-1]
    early = slice(index(clock, FIT[0]), index(clock, FIT[1])+1)
    references, rows, values, versions = {}, [], {}, set()
    for root in roots:
        for run in runs(root):
            meta = read_json(run/"run_meta.json")
            case = read_json(run/"case_bundle/case.json")
            driver = read_json(run/"native_raw/driver.json")
            info = sticky_settings(case, driver)
            versions.add(version(meta["solver_version"]))
            if (not info["between_bodies"] or meta["case_sha256"] != fingerprint(case)
                    or case["hashes"]["solids_sha256"] != target.info["hashes"]["solids_sha256"]
                    or not np.isclose(driver["dt_s"]*driver["steps"], LATE[0], atol=1e-12, rtol=0)):
                raise ValueError(f"Unmatched solid, filter or calibration window in {run}")
            if key(info) in values:
                raise ValueError(f"Duplicate calibration point {key(info)}")
            values[key(info)] = None
            rec = read_json(run/"summary.json")
            cost = read_json(run/"cost.json")
            row = dict(info, run_id=run.name, case_sha256=meta["case_sha256"], status=rec["status"],
                       worker_sha256=meta["solver_version"]["worker_sha256"],
                       executable_sha256=meta["solver_version"]["executable_sha256"],
                       solid_solid_ccd_hits=None, tet_inversion_failures=None,
                       final_time_s=rec["final_time_s"], accepted_segments=cost["accepted_segments"],
                       rejections=cost["bisection_rejections"], reason=None, min_segment_det_F=None,
                       free=None, speed_m_s=None, distance_mm=None, speed_error=None, distance_error=None,
                       rmse_6_12_m_s=None, peak_speed_m_s=None)
            if rec["status"] == "completed" or rec.get("failure_phase") == "audit":
                audit = read_json(run/"audit.json")
                for field in ("solid_solid_ccd_hits", "tet_inversion_failures"):
                    row[field] = audit[field]
            if rec["status"] == "completed":
                result, data, _, gap = measure_run(run, paths, references=references)
                if not np.array_equal(clock, data[:, 0]):
                    raise ValueError(f"Unmatched calibration clock in {run}")
                _, d1, v1, _ = data[-1]
                values[key(info)] = data
                row.update(min_segment_det_F=result["min_segment_det_F"], speed_m_s=v1,
                           rmse_6_12_m_s=np.sqrt(np.mean((data[early, 2]-target.values[early, 2])**2)),
                           peak_speed_m_s=data[:, 2].max(),
                           distance_mm=1e3*d1, speed_error=v1/v-1, distance_error=d1/d-1,
                           free=bool(v1 > 0 and gap[-1] > info["dhat_a_m"]))
            elif rec["status"] == "partial" and rec["failure_phase"] == "solve":
                row["reason"] = rec["reason"].strip().splitlines()[-1]
            elif rec["status"] == "failed" and rec["failure_phase"] == "audit" and not audit["passed"]:
                row["reason"] = "Independent geometry replay failed"
            else:
                raise ValueError(f"Unexpected failed experiment in {run}")
            rows.append(row)
    if len(versions) != 1:
        raise ValueError("Mixed workers in calibration grid")
    return sorted(rows, key=key), values, versions.pop()


def write_table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def evaluate(roots, paths, target, values, binary):
    held = {}
    for root in roots:
        for run in runs(root):
            tr = load(run, paths)
            i = index(tr.values[:, 0], LATE[0])
            k = key(tr.info)
            if (version(tr.info) != binary or not tr.info["between_bodies"] or k in held
                    or values.get(k) is None or not np.array_equal(tr.values[:, 0], target.values[:, 0])
                    or tr.info["hashes"]["solids_sha256"] != target.info["hashes"]["solids_sha256"]):
                raise ValueError(f"Unmatched or duplicate validation run {run}")
            np.testing.assert_allclose(tr.values[:i+1], values[k], rtol=1e-8, atol=1e-11,
                                       err_msg="Rerun does not reproduce the fitted prefix")
            held[k] = tr
    return held


def compare(native_runs, roots, validation, out, video=False):
    paths = Paths()
    tracks = [load(r, paths) for r in native_runs]
    check_common([(t.info, t.values) for t in tracks])
    native = {t.arm: t for t in tracks}
    if len(tracks) != len(NATIVE) or set(native) != set(NATIVE) or len({t.info["solver"] for t in tracks}) != 1:
        raise ValueError("Expected four matched native controls")
    target = native["thin_liquid"]
    rows, values, binary = trials(paths, roots, target)
    best = choose(rows)
    out.mkdir(parents=True, exist_ok=True)
    write_table(out/"grid.csv", rows)
    print("Selected", key(best), best["speed_m_s"], best["distance_mm"], flush=True)
    if not validation:
        return
    held = evaluate(validation, paths, target, values, binary)
    if key(best) not in held:
        raise ValueError("Missing independent rerun of the selected parameters")
    ordered = sorted(held)
    series = [*tracks, *(held[k] for k in ordered)]
    save_json(out/"validation.json", dict(target=target.arm, fit_s=LATE[0], end_s=LATE[1],
              selected=key(best), selected_run_id=held[key(best)].info["run_id"], sources=[tr.info for tr in series]))
    metrics = []
    for tr in series:
        row = summarize(tr, target, held[key(best)])
        row["rmse_6_12_m_s"] = row.pop("fit_rmse_m_s")
        row.update(run_id=tr.info["run_id"], dhat_a_m=tr.info.get("dhat_a_m"),
                   adhesion_set=tr.info.get("adhesion_set"))
        metrics.append(row)
    write_table(out/"summary.csv", metrics)
    with (out/"validation.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["run_id", "arm", "t_s", "distance_m", "speed_m_s", "compression", "gap_m"])
        for tr in series:
            for i, row in zip(tr.tr.outer, tr.values):
                writer.writerow([tr.info["run_id"], tr.arm, *row, tr.gap[i]])
    if __package__:
        from .rebound_views import calibrated
    else:
        from rebound_views import calibrated
    calibrated(native, held[key(best)], list(held.values()), out, video)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("native", type=Path, nargs="+")
    p.add_argument("--grid", type=Path, nargs="+", required=True)
    p.add_argument("--validate", type=Path, nargs="+")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--video", action="store_true")
    args = p.parse_args()
    compare(args.native, args.grid, args.validate, args.out, args.video)
