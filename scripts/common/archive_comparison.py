"""Archive full-window runs from one verified suite, listing any missing arms and solvers."""
import argparse
import csv
from pathlib import Path
import shutil
import statistics

from sphbench.io import csv_rows, read_json, save_json, sha256
from sphbench.metrics import measure
from sphbench.review import export_review
from sphbench.visuals import compare


RUN_FILES = ("metrics.csv", "summary.json", "audit.json", "cost.json",
             "standard_trajectory/index.json", "review_seq/sequence_manifest.json")
GALLERY_FILES = ("comparison_curves.png", "comparison_keyframes.png", "comparison_table.csv")
LOCAL_FILES = ("comparison_table.md", "comparison_side_by_side.mp4", "playback.json")


def diagnostics(run):
    case = read_json(run / "case_bundle/case.json")
    audit = read_json(run / "audit.json")
    meta = read_json(run / "run_meta.json")
    row = dict(arm=case["arm_id"], solver=meta["solver"], counts=case["counts"],
               case_sha256=meta["case_sha256"], inputs=case["hashes"],
               benchmark_commit=meta["benchmark_version"]["git_commit"],
               benchmark_dirty=meta["benchmark_version"]["dirty"],
               executable_sha256=meta["solver_version"].get("executable_sha256"))
    if meta["solver"] in ("sphipc_cuda", "sphipc_cpu"):
        steps, rejected, checks = [], 0, []
        for stage, cert in zip(case["stages"], audit["stages"], strict=True):
            raw = run / "native_raw" / stage["name"]
            counts = [int(s["newton_count"]) for s in csv_rows(raw / "steps.csv")]
            if len(counts) != cert["accepted_segments"]:
                raise ValueError(f"Step trace disagrees with replay in {raw}")
            steps.extend(counts)
            rejected += sum(1 for _ in csv_rows(raw / "rejections.csv"))
            checks.append([cert[key] for key in ("fluid_solid_hits", "solid_solid_hits", "tet_segment_failures")])
        if not audit["passed"] or any(map(any, checks)) or audit.get("spawn_clearance_failures", 0):
            raise ValueError(f"Failed native replay in {run}")
        if case["counts"]["liquid_slots"] and not audit["mass_budget_passed"]:
            raise ValueError(f"Failed mass budget in {run}")
        row.update(solver_commit=meta["solver_version"].get("git_commit"), stage_failures=checks,
                   newton_total=sum(steps), newton_median=statistics.median(steps),
                   newton_max=max(steps), accepted=len(steps), rejected=rejected)
    return row


def archive(batch, runs, target, *, remeasure=False, stride=1, fixed_bounds=False, detail_time_s=None):
    doc = read_json(batch / "suite_manifest.json")
    spec = doc["definition"]
    if remeasure:
        for run in runs:
            measure(run)
    records = [diagnostics(run) for run in runs]
    gallery = compare(batch, runs=runs, dual_view_keyframes=True, fixed_bounds=fixed_bounds,
                      detail_time_s=detail_time_s)
    target.mkdir(parents=True, exist_ok=True)
    for run, record in zip(runs, records, strict=True):
        export_review(run, stride=stride, with_tets=True)
        review = run / "review_seq/sequence_manifest.json"
        frames = read_json(review)["frames"]
        for frame in frames:
            for key in ("ply", "obj", "vtu"):
                if key in frame and not (review.parent / frame[key]).stat().st_size:
                    raise ValueError(f"Empty {key} frame in {run}")
        record.update(run=run.relative_to(batch).as_posix(), review_frames=len(frames),
                      sha256={name: sha256(run / name) for name in RUN_FILES})
    with (target / "curves.csv").open("w", encoding="utf8", newline="") as f:
        columns = list(dict.fromkeys(k for r in runs for k in next(csv_rows(r / "metrics.csv"))))
        writer = csv.DictWriter(f, fieldnames=["arm", "solver", *columns], lineterminator="\n")
        writer.writeheader()
        for run, record in zip(runs, records, strict=True):
            for row in csv_rows(run / "metrics.csv"):
                writer.writerow(dict(arm=record["arm"], solver=record["solver"], **row))
    pictures = list(GALLERY_FILES)
    if detail_time_s is not None:
        pictures.append("comparison_detail.png")
    for name in pictures:
        shutil.copyfile(gallery / name, target / name)
    compared = read_json(gallery / "comparison_manifest.json")
    save_json(target / "index.json", dict(
        suite=spec["suite_id"], resolution=spec["resolution"], batch_id=batch.name,
        preflight=doc["preflight"], verified_sha256=sha256(batch / "suite_manifest.json"),
        omitted_arms=compared["omitted_arms"], omitted_solvers=compared["omitted_solvers"], runs=records,
        gallery_sha256={k: sha256(gallery / k) for k in [*pictures, *LOCAL_FILES]},
        curves_sha256=sha256(target / "curves.csv")))
    return gallery


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path)
    parser.add_argument("runs", type=Path, nargs="+", help="Run directories below this verified batch")
    parser.add_argument("--target", type=Path, required=True, help="Compact report directory")
    parser.add_argument("--remeasure", action="store_true")
    parser.add_argument("--fixed-bounds", action="store_true",
                        help="keep the first arm's configured camera bounds for the MP4 and the keyframes")
    parser.add_argument("--detail-time-s", type=float, help="also archive a shared outer-frame close-up of the solids")
    parser.add_argument("--stride", type=int, default=1)
    args = parser.parse_args()
    print(archive(args.batch.resolve(), [r.resolve() for r in args.runs], args.target.resolve(),
                  remeasure=args.remeasure, stride=args.stride, fixed_bounds=args.fixed_bounds,
                  detail_time_s=args.detail_time_s))
