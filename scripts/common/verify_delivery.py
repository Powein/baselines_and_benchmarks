"""Verify archived CUDA/Jeske comparisons and rebuild the three delivery tables."""
import argparse
import csv
from collections import Counter
from itertools import product
from math import fsum
from pathlib import Path
from stat import S_ISREG
from tempfile import TemporaryDirectory

import imageio_ffmpeg

from archive_comparison import GALLERY_FILES, LOCAL_FILES, RUN_FILES, diagnostics
from sphbench.io import Paths, csv_rows, fingerprint, identifier, read_json, save_json, sha256
from sphbench.ir import build, validate, verify_controls
from sphbench.trajectory import Trajectory


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_hash(path, digest):
    require(sha256(path) == digest, f"SHA-256 mismatch: {path}")


def check_visuals(folder):
    for index in folder.glob("*.json"):
        digest = read_json(index)["sha256"]
        if isinstance(digest, str):
            check_hash(index.with_suffix(".png"), digest)
        else:
            for name, value in digest.items():
                check_hash(folder / name, value)


def indexed_comparisons(report):
    paths = sorted(report.glob("*/index.json"))
    require(paths, f"No comparison indices in {report}")
    for path in paths:
        data = read_json(path)
        pilot = path.parent.name.endswith("_pilot")
        if not pilot:
            require(path.parent.name == data["suite"] and not data["omitted_arms"]
                    and not data["omitted_solvers"], f"Incomplete official comparison: {path}")
        hashes = data["gallery_sha256"]
        require(set(GALLERY_FILES + LOCAL_FILES) <= hashes.keys(), f"Missing gallery hashes: {path}")
        for name in hashes.keys() - set(LOCAL_FILES):
            check_hash(path.parent / name, hashes[name])
        check_hash(path.parent / "curves.csv", data["curves_sha256"])
        if "repellent_curves_sha256" in data:
            check_hash(path.parent / "repellent_curves.png", data["repellent_curves_sha256"])
        yield data, pilot


def check_coverage(index, manifest, batch):
    spec = manifest["definition"]
    require(manifest["status"] == "verified" and spec["suite_id"] == index["suite"]
            and spec["resolution"] == index["resolution"] and manifest["validation_window_s"] is None,
            f"Expected a verified full-window batch: {batch}")
    flags = manifest["preflight"]
    require(flags == index["preflight"] and set(flags) == set(spec["arms"])
            and all(v is True for v in flags.values()), f"Incomplete preflight: {batch}")
    arms, solvers = set(spec["arms"]), set(manifest["solvers"])
    require(set(index["omitted_arms"]) <= arms and set(index["omitted_solvers"]) <= solvers,
            f"Unknown omissions: {batch}")
    arms.difference_update(index["omitted_arms"])
    solvers.difference_update(index["omitted_solvers"])
    pairs = [(r["arm"], r["solver"]) for r in index["runs"]]
    require(pairs and len(pairs) == len(set(pairs)) and set(pairs) == set(product(arms, solvers)),
            f"Duplicate or missing arm/solver pair: {batch}")


def check_inputs(report, paths):
    """Recreate inputs from the checkout, without historical runs or solver binaries."""
    runs = {}
    for row in csv_rows(report / "runs.csv"):
        key = (row["suite"], row["resolution"], row["arm"], row["solver"])
        require(key not in runs, f"Duplicate run: {key}")
        runs[key] = row["case_sha256"]
    batches = set()
    expected = set(product({key[0] for key in runs}, ("base", "standard", "fine")))
    count = 0
    for row in csv_rows(report / "verification.csv"):
        sid, tier = identifier(row["suite"]), row["resolution"]
        key = sid, tier
        require(key in expected and key not in batches, f"Unexpected input batch: {key}")
        batches.add(key)
        spec = read_json(paths.root / "suites" / f"{sid}.json")
        full = spec["resolution"] == tier
        require(spec["suite_id"] == sid and str(full) == row["full_window_tier"]
                and len(spec["arms"]) == int(row["control_arms"]), f"Protocol mismatch: {key}")
        with TemporaryDirectory() as temp:
            bundles = [build(paths, spec["case_id"], arm, tier, Path(temp) / identifier(arm))
                       for arm in spec["arms"]]
            controls = verify_controls(bundles, spec["baseline_arm"], spec["varied_fields"],
                                       spec.get("expected_invariants", ()))
            require(fingerprint(controls) == row["controls_sha256"], f"Changed inputs: {key}")
            if full:
                for arm, bundle in zip(spec["arms"], bundles, strict=True):
                    digest = fingerprint(read_json(bundle / "case.json"))
                    for solver in spec["solvers"]:
                        run = sid, tier, arm, solver
                        require(runs.pop(run, None) == digest, f"Missing or changed full-window input: {run}")
            count += len(bundles)
    require(batches and batches == expected and not runs, "Missing batches or unexpected runs")
    return len(batches), count


def verify_matrix(matrix, definitions, inputs):
    """Use the recorded batches, even if the checkout has changed since publication."""
    entries = read_json(matrix)
    expected = {f"{sid}/{tier}" for sid in definitions for tier in ("base", "standard", "fine")}
    require(set(entries) == expected, f"Missing or extra verification batches: {set(entries) ^ expected}")
    rows = []
    for label, entry in sorted(entries.items()):
        sid, level = label.split("/")
        batch = matrix.parent / sid / identifier(entry["batch"])
        check_hash(batch / "suite_manifest.json", entry["manifest"])
        doc = read_json(batch / "suite_manifest.json")
        spec = doc["definition"]
        official = definitions[sid]["resolution"] == level
        require(doc["status"] == "verified" and spec == dict(definitions[sid], resolution=level)
                and doc["validation_window_s"] is None, f"Protocol mismatch: {batch}")
        arms = spec["arms"]
        require(set(entry["bundles"]) == set(arms) == set(doc["preflight"]), f"Arm mismatch: {batch}")
        bundles = [batch / "bundles" / identifier(arm) for arm in arms]
        controls = verify_controls(bundles, spec["baseline_arm"], spec["varied_fields"],
                                   spec.get("expected_invariants", ()))
        require(controls == doc["controls"], f"Controlled fields changed: {batch}")
        counts, contacts, forces = [], [], []
        for arm, bundle in zip(arms, bundles, strict=True):
            record = entry["bundles"][arm]
            case = read_json(bundle / "case.json")  # verify_controls already validated the payloads.
            require(fingerprint(case) == record["sha256"] and case["arm_id"] == arm
                    and case["resolution"] == level and case["case_id"] == spec["case_id"],
                    f"Verification input mismatch: {bundle}")
            if official:
                require(record["sha256"] == inputs[sid, arm], f"Full-window input mismatch: {bundle}")
            check_hash(bundle / "preflight.json", record["preflight"])
            health = read_json(bundle / "preflight.json")
            require(doc["preflight"][arm] is True and health["passed"] is True,
                    f"Failed preflight: {bundle}")
            contacts.append(int(health["native"]["active"]))
            forces.append(float(health["native"]["free_force_l2_N"]))
            counts.append(case["counts"])
        rows.append(dict(suite=sid, resolution=level, full_window_tier=official,
                         control_arms=len(arms), checks_passed=len(counts), peak_initial_contacts=max(contacts),
                         max_free_force_l2_N=max(forces), max_slots=max(c["liquid_slots"] for c in counts),
                         max_tets=max(c["fem_tetrahedra"] for c in counts), batch_id=batch.name,
                         verification_sha256=entry["manifest"], controls_sha256=fingerprint(controls)))
    return rows


def review_files(run, tr, record):
    review = run / "review_seq"
    frames = read_json(review / "sequence_manifest.json")["frames"]
    require(len(frames) == len(tr.outer) == record["review_frames"], f"Review length mismatch: {run}")
    fields = {"ply"}
    if record["counts"]["surface_triangles"]:
        fields.add("obj")
    if record["counts"]["fem_tetrahedra"]:
        fields.add("vtu")
    for frame, i in zip(frames, tr.outer, strict=True):
        require(frame["accepted_frame"] == i and frame["t_s"] == tr.t[i]
                and fields == frame.keys() & {"ply", "obj", "vtu"}, f"Invalid Review frame {i}: {run}")
        for key in fields:
            path = review / frame[key]
            info = path.stat()
            require(S_ISREG(info.st_mode) and info.st_size, f"Invalid or empty Review file: {path}")
    return {k: len(frames) for k in ("ply", "obj", "vtu") if k in fields}


def inspect_run(batch, record, external):
    run = batch / record["run"]
    require(run.resolve().is_relative_to(batch.resolve()), f"Run is outside the indexed batch: {run}")
    require(set(record["sha256"]) == set(RUN_FILES), f"Incomplete file index: {run}")
    for name, digest in record["sha256"].items():
        check_hash(run / name, digest)
    case = validate(run / "case_bundle")
    require(fingerprint(case) == record["case_sha256"], f"Changed input: {run}")
    live = diagnostics(run)
    require(all(record[k] == v for k, v in live.items()), f"Run diagnostics changed: {run}")
    summary, audit = read_json(run / "summary.json"), read_json(run / "audit.json")
    tr = Trajectory(run / "standard_trajectory")
    solver = record["solver"]
    require(summary["status"] == "completed" and read_json(run / "run_meta.json")["status"] == "completed"
            and (summary["case"], summary["arm"], summary["resolution"], summary["solver"])
            == (case["case_id"], record["arm"], case["resolution"], solver)
            and (tr.info["case_id"], tr.info["arm_id"], tr.info["resolution"])
            == (case["case_id"], record["arm"], case["resolution"])
            and abs(summary["completed_ratio"] - 1) < 1e-10
            and abs(summary["target_time_s"] - fsum(s["duration_s"] for s in case["stages"])) < 1e-10
            and abs(tr.t[-1] - summary["target_time_s"]) < 1e-10 and tr.nf == case["counts"]["liquid_slots"],
            f"Incomplete or mismatched trajectory: {run}")
    files = review_files(run, tr, record)
    peak = max(int(r["active_liquid"] or 0) for r in csv_rows(run / "metrics.csv"))
    failures, ledger = None, {}
    if solver == "sphipc_cuda":
        require(live["accepted"] == summary["accepted_segments"]
                and live["rejected"] == summary["bisection_rejections"]
                and peak == summary.get("max_active_particles", tr.nf), f"Native counters disagree: {run}")
        failures = "/".join(str(sum(col)) for col in zip(*live["stage_failures"], strict=True))
        if case["emitters"]:
            final = case["counts"]["initial_active_liquid"] + summary["spawned_particles"] - summary["despawned_particles"]
            require(summary["spawn_clearance_failures"] == 0 and final == tr.frame(-1).active_fluid.sum(),
                    f"Emitter balance mismatch: {run}")
        elif tr.nf:
            require(summary["active_liquid_mass_drift_rel"] == 0, f"Mass drift: {run}")
    elif solver == "jeske23":
        source = external.get(run.name)
        require(source and source["solver"] == solver and source["sha256"] == record["case_sha256"]
                and source["metrics_sha256"] == record["sha256"]["metrics.csv"]
                and source["executable_sha256"] == record["executable_sha256"], f"Unmatched Jeske ledger: {run}")
        ledger = source["endpoint_ledger"]
        require(ledger["peak"] == peak and ledger["mass_error_kg"] == ledger["nozzle_interior_samples"] == 0
                and ledger["births"] + ledger["reentries"] - ledger["exited"] == ledger["final"]
                == tr.frame(-1).active_fluid.sum(), f"Jeske balance mismatch: {run}")
    else:
        raise ValueError(f"Unsupported delivery solver: {solver}")
    row = dict(case=summary["case"], resolution=summary["resolution"], solver=solver, arm=record["arm"],
               duration_ms=summary["target_time_s"] * 1000, liquid_slots=tr.nf, peak_active=peak,
               p1_tets=case["counts"]["fem_tetrahedra"], wall_s=summary["wall_time_s"],
               peak_vram_mib=summary["peak_vram_mib"], peak_ram_mib=summary["peak_ram_mib"],
               accepted=live.get("accepted"), rejected=live.get("rejected"), newton_total=live.get("newton_total"),
               newton_median=live.get("newton_median"), newton_max=live.get("newton_max"), audit=audit["passed"],
               stage_ccd_fluid_solid_solid_inversion=failures, min_det_F=summary.get("min_segment_det_F"),
               spawn_failures=summary.get("spawn_clearance_failures"),
               births=summary.get("spawned_particles", ledger.get("births")),
               exits=summary.get("despawned_particles", ledger.get("exited")),
               external_reentries=ledger.get("reentries"), external_mass_error_kg=ledger.get("mass_error_kg"),
               external_nozzle_interior_samples=ledger.get("nozzle_interior_samples"),
               active_mass_drift_rel=summary.get("active_liquid_mass_drift_rel"),
               mass_budget_passed=audit.get("mass_budget_passed"),
               max_mass_check_error_kg=audit.get("mass_balance_error_kg"), review_frames=record["review_frames"])
    return row, files


def totals(rows, binaries, files):
    native = [r for r in rows if r["solver"] == "sphipc_cuda"]
    others = [r for r in rows if r["solver"] == "jeske23"]
    require(len(binaries) == 1 and all(binaries), "Expected one CUDA executable fingerprint")
    require(len({r["run"] for r in rows}) == len(rows), "Duplicate run")
    vr, suite, arm = max((r["peak_vram_mib"], r["suite"], r["arm"]) for r in native)
    errors = [r["max_mass_check_error_kg"] for r in native if r["max_mass_check_error_kg"] is not None]
    return dict(official=len(rows), cuda=len(native), jeske=len(others), cuda_exe_sha256=next(iter(binaries)),
                cuda_wall_s=fsum(r["wall_s"] for r in native), jeske_wall_s=fsum(r["wall_s"] for r in others),
                cuda_peak_mib=vr, peak_suite=suite, peak_arm=arm,
                cuda_accepted=sum(r["accepted"] for r in native), cuda_rejected=sum(r["rejected"] for r in native),
                cuda_newton=sum(r["newton_total"] for r in native), cuda_max_newton=max(r["newton_max"] for r in native),
                cuda_max_mass_error_kg=max(errors, default=None), reviews=sum(r["review_frames"] for r in rows),
                emitters=sum(r["births"] is not None for r in native),
                fixed=sum(r["active_mass_drift_rel"] is not None for r in native),
                dry=sum(r["liquid_slots"] == 0 for r in native), review_files=dict(files),
                movie_frames=sum({r["suite"]: r["movie_frames"] for r in rows}.values()))


def check_extensions(path, rows, records):
    """Match the independent extension table by physical case, arm and resolution."""
    def key(row):
        return row["case"], row["arm"], row["resolution"]

    table = {key(r): r for r in rows if r["solver"] == "sphipc_cuda"}
    seen = set()
    for item in csv_rows(path):
        k = key(item)
        require(k in table and k not in seen, f"Unknown or duplicate extension: {k}")
        seen.add(k)
        r = table[k]
        hashes = records[r["run"]]["sha256"]
        require(item["case_sha256"] == r["case_sha256"] and int(item["accepted"]) == r["accepted"]
                and abs(float(item["wall_s"]) - r["wall_s"]) < 1e-5
                and item["metrics_sha256"] == hashes["metrics.csv"]
                and item["summary_sha256"] == hashes["summary.json"]
                and item["audit_sha256"] == hashes["audit.json"],
                f"Inconsistent extension: {k}")
    cases = {case for case, _, _ in seen}
    require(seen and seen == {k for k in table if k[0] in cases}, f"Missing extension arms: {path}")


def rebuild(report, runs, matrix, *, jeske=None, extensions=None):
    check_visuals(report / "visual")
    external = {}
    if jeske:
        reference = read_json(jeske)
        for name, digest in reference["sha256"].items():
            check_hash(jeske.parent / name, digest)
        for source in reference["runs"]:
            require(source["run_id"] not in external, f"Duplicate ledger: {source['run_id']}")
            external[source["run_id"]] = source
    definitions, inputs, records = {}, {}, {}
    rows, binaries, files = [], set(), Counter()
    for index, pilot in indexed_comparisons(report):
        sid = identifier(index["suite"])
        batch = runs / sid / identifier(index["batch_id"])
        check_hash(batch / "suite_manifest.json", index["verified_sha256"])
        manifest = read_json(batch / "suite_manifest.json")
        check_coverage(index, manifest, batch)
        spec = manifest["definition"]
        gallery = batch / "compare"
        for name, digest in index["gallery_sha256"].items():
            check_hash(gallery / name, digest)
        playback = read_json(gallery / "playback.json")
        frames, _ = imageio_ffmpeg.count_frames_and_secs(gallery / "comparison_side_by_side.mp4")
        require(frames == len(playback["time_s"]) and len({p["view"] for p in playback["keyframe_panels"]}) >= 2,
                f"Invalid comparison playback: {gallery}")
        if not pilot:
            require(set(manifest["solvers"]) == set(spec["solvers"]),
                    f"Incomplete solver selection: {batch}")
            definitions[sid] = spec
        for record in index["runs"]:
            arm = identifier(record["arm"])
            case = validate(batch / "bundles" / arm)
            require(fingerprint(case) == record["case_sha256"] and case["case_id"] == spec["case_id"]
                    and case["arm_id"] == arm and case["resolution"] == spec["resolution"],
                    f"Wrong batch input: {batch}/{arm}")
            row, counts = inspect_run(batch, record, external)
            if pilot:
                continue
            inputs[sid, arm] = record["case_sha256"]
            if row["solver"] == "sphipc_cuda":
                binaries.add(record["executable_sha256"])
            files.update(counts)
            # Keep report paths portable when the raw tree is mounted elsewhere.
            relative = (Path("runs") / report.name / sid / batch.name / record["run"]).as_posix()
            records[relative] = record
            rows.append(dict(suite=sid, **row, movie_frames=frames, run=relative, case_sha256=record["case_sha256"],
                             review_sha256=record["sha256"]["review_seq/sequence_manifest.json"]))
    if extensions:
        check_extensions(extensions, rows, records)
    verified = verify_matrix(matrix, definitions, inputs)
    return rows, verified, totals(rows, binaries, files)


def publish(report, tables, out=None):
    """Default to verification. Never rewrite historical evidence to make a check pass."""
    rows, verified, summary = tables
    if out is not None:
        out.mkdir(parents=True, exist_ok=False)
    for name, data in (("runs.csv", rows), ("verification.csv", verified)):
        values = [{k: "N/A" if v is None else str(v) for k, v in row.items()} for row in data]
        if out is None:
            require(list(csv_rows(report / name)) == values, f"Recomputed table differs: {name}")
        else:
            with (out / name).open("x", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=values[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(values)
    if out is None:
        require(read_json(report / "totals.json") == summary, "Recomputed totals differ: totals.json")
    else:
        save_json(out / "totals.json", summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, help="compact report with one index.json per suite")
    parser.add_argument("runs", type=Path, nargs="?", help="original run tree, with <suite>/<batch> directories")
    parser.add_argument("--inputs-only", action="store_true", help="rebuild inputs from the checkout without runs")
    parser.add_argument("--matrix", type=Path, help="three-tier batch index (default: RUNS/matrix/matrix.json)")
    parser.add_argument("--jeske", type=Path, help="endpoint ledger index required for Jeske runs")
    parser.add_argument("--extensions", type=Path, help="cross-check a completed.csv extension table")
    parser.add_argument("--out", type=Path, help="write to a new directory instead of comparing published tables")
    args = parser.parse_args()
    if args.inputs_only:
        if any((args.runs, args.matrix, args.jeske, args.extensions, args.out)):
            parser.error("--inputs-only takes only the report directory")
        batches, count = check_inputs(args.report, Paths())
        print(f"Verified {count} inputs across {batches} batches (no solver or preflight)")
        return
    if not args.runs:
        parser.error("provide the run tree or use --inputs-only")
    tables = rebuild(args.report, args.runs, args.matrix or args.runs / "matrix/matrix.json",
                     jeske=args.jeske, extensions=args.extensions)
    publish(args.report, tables, args.out)
    print(f"{'Wrote' if args.out else 'Verified'} {len(tables[0])} runs, {len(tables[1])} preflight batches, "
          f"{tables[2]['cuda_accepted']} accepted CUDA segments")


if __name__ == "__main__":
    main()
