"""Read the exact Phase 2R-1 manifest runs; separate accepted and all-attempt timings."""
import argparse
import csv
import re
from pathlib import Path

import numpy as np

from sphbench.io import csv_rows, fingerprint, read_json


def stage_profile(job, phy):
    timed = list(csv_rows(job/"joint_timing.csv"))
    rejects = list(csv_rows(job/"rejections.csv"))
    solves = list(csv_rows(job/"linear_solves.csv"))
    wall = read_json(job/"solver_command.json")["wall_time_s"]
    accepted = sum(float(r["total_ms"]) for r in timed)
    fields = ("prepare_ms", "iteration_ms", "check_ms", "factorization_ms", "preconditioner_build_ms", "back_substitution_ms")
    linear = {k:sum(float(r[k]) for r in solves) for k in fields}
    correction, displacement = [], []
    for r in rejects:
        match = re.search(r"velocity_step=([0-9.e+-]+)", r["reason"])
        if match:
            v = float(match[1])
            correction.append(v)
            displacement.append(v*(float(r["attempt_end_s"])-float(r["time_start_s"])))
    return dict(native_s=wall, accepted_s=accepted/1000, rejected=len(rejects),
                newton_median=float(np.median([int(r["newton_count"]) for r in csv_rows(job/"steps.csv")])),
                rejected_direction_above_tol=sum(v > phy["newton_tol"] for v in correction),
                rejected_velocity_median_m_s=float(np.median(correction)) if correction else None,
                rejected_min_correction_m=min(displacement, default=None),
                peak_MiB=max(int(r["gpu_peak_bytes"]) for r in timed)/2**20,
                **{k+"_pct_accepted":100*sum(float(r[k+"_ms"]) for r in timed)/accepted for k in
                   ("fluid","surface_wetting","pressure_repulsion","linear","sparse_assembly","line_search","elasticity")},
                linear_all_attempts_s=sum(linear.values())/1000,
                **{k.removesuffix("_ms")+"_pct_linear":100*v/sum(linear.values()) for k,v in linear.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    rows = []
    for manifest in sorted(args.archive.glob("g1_*/comparison_manifest.json")):
        for entry in read_json(manifest)["runs"]:
            run = manifest.parent/entry["path"]
            case = read_json(run/"case_bundle/case.json")
            if fingerprint(case) != entry["case_sha256"]:
                raise ValueError(f"Input differs from archived case: {run}")
            for stage in case["stages"]:
                rows.append(dict(case=case["case_id"], arm=entry["arm"], stage=stage["name"],
                                 **stage_profile(run/"native_raw"/stage["name"], case["physics"])))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
