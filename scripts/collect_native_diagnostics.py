"""Archive exact native CSVs behind a comparison and summarize recorded accepted-step costs."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import shutil

import numpy as np

from sphbench.io import csv_rows, read_json


def collect(gallery):
    manifest = read_json(gallery/"comparison_manifest.json")
    records = []
    for entry in manifest["runs"]:
        run = gallery/entry["path"]
        case = read_json(run/"case_bundle/case.json")
        audit = read_json(run/"audit.json")
        offset = 0.
        for stage, certificate in zip(case["stages"], audit["stages"], strict=True):
            job = run/"native_raw"/stage["name"]
            local = Path("native")/entry["arm"]/entry["solver"]/stage["name"]
            out = gallery/local
            out.mkdir(parents=True, exist_ok=True)
            for name in ("steps.csv","joint_timing.csv","rejections.csv","segments.csv"):
                shutil.copyfile(job/name, out/name)
            steps = list(csv_rows(out/"steps.csv"))
            timing = list(csv_rows(out/"joint_timing.csv"))
            segments = list(csv_rows(out/"segments.csv"))
            rejects = list(csv_rows(out/"rejections.csv"))
            if len(steps) != len(segments) or len(steps) != certificate["accepted_segments"]:
                raise ValueError(f"Segment count differs from audit in {job}")
            wall = np.array([float(s["step_wall_ms"]) for s in steps])
            newton = np.array([int(s["newton_count"]) for s in steps])
            worst = int(wall.argmax())
            outer = np.array([int(s["outer_frame"]) for s in segments])
            outer_accepted_ms = np.bincount(outer, weights=wall)
            parts = ("neighborhood","fluid","fluid_solid_contact","solid_solid_contact","elasticity",
                     "sparse_assembly","linear","line_search","geometry","diagnostics","other")
            part_ms = {k:sum(float(t[k+"_ms"]) for t in timing) for k in parts}
            hot = max(part_ms, key=part_ms.get)
            total_ms = sum(float(t["total_ms"]) for t in timing)
            reasons = Counter(r["reason"].partition(":")[0] for r in rejects)
            records.append(dict(case=case["case_id"], arm=entry["arm"], solver=entry["solver"], stage=stage["name"],
                window_start_ms=offset*1000, window_end_ms=(offset+stage["duration_s"])*1000,
                native_wall_s=read_json(job/"solver_command.json")["wall_time_s"],
                outer_frames=certificate["completed_frames"], accepted=len(steps), rejected=len(rejects),
                rejection_reasons=" | ".join(f"{key} ({n})" for key,n in reasons.items()),
                newton_median=np.median(newton), newton_max=newton.max(), accepted_p50_ms=np.median(wall),
                accepted_p95_ms=np.percentile(wall,95), accepted_max_ms=wall[worst], accepted_above_10s=int((wall>10000).sum()),
                slowest_step_id=steps[worst]["step_id"], slowest_outer=int(outer[worst]),
                slowest_begin_ms=1000*(offset+float(steps[worst]["time_start_s"])),
                slowest_end_ms=1000*(offset+float(steps[worst]["time_end_s"])),
                outer_max_accepted_ms=outer_accepted_ms.max(), hot_category=hot,
                hot_share=part_ms[hot]/total_ms if total_ms else None,
                gpu_peak_mib=max(int(t["gpu_peak_bytes"]) for t in timing)/2**20,
                fluid_solid_hits=certificate["fluid_solid_hits"], solid_solid_hits=certificate["solid_solid_hits"],
                inversions=certificate["tet_segment_failures"], mass_budget_passed=certificate["mass_budget_passed"],
                mass_check_error_kg=certificate["mass_balance_error_kg"], raw_csv_path=local.as_posix()))
            offset += stage["duration_s"]
    with (gallery/"native_diagnostics.csv").open("w",encoding="utf-8",newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("galleries", type=Path, nargs="+")
    for gallery in parser.parse_args().galleries:
        collect(gallery)
