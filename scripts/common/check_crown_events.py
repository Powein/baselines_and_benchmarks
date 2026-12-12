"""Cross-check crown retreat, detachment and cup overflow using stable particle IDs."""
import argparse
import csv
from pathlib import Path

import numpy as np

from sphbench.io import csv_rows, read_json
from sphbench.probes import components
from sphbench.trajectory import Trajectory


def inspect_crown(run):
    tr = Trajectory(run/"standard_trajectory")
    case = read_json(run/"case_bundle/case.json")
    opt = case["probes"]["crown"]
    dx = case["physics"]["diameter"]
    groups = {g["name"]: g["id"] for g in case["groups"]}
    pool = tr.data["body_id"][:tr.nf] == groups["pool"]
    floor_y = tr.data["x_ref"][tr.data["body_id"] == groups["cup"], 1].min()
    rows = list(csv_rows(run/"metrics.csv"))
    if (case["emitters"] or case["outflows"]
            or not np.array_equal([float(r["t_s"]) for r in rows], tr.t)):
        raise ValueError(f"Expected a fixed inventory and all accepted endpoints in {run}")
    heights = np.array([float(r["crown_height_m"]) for r in rows])
    peak = int(heights.argmax())
    if peak == len(rows)-1 or heights[peak] == 0:
        raise ValueError(f"No post-peak sample in {run}")
    # A large height step can mark a change in connected component membership.
    before = peak + int(np.argmin(np.diff(heights[peak:])))
    vanished = np.flatnonzero(heights[peak:] == 0.)

    def check(i):
        x = tr.data["x"][i, :tr.nf]
        count, labels = components(x, dx)
        main = labels == np.bincount(labels[pool], minlength=count).argmax()
        radius = np.hypot(x[:, 0], x[:, 2])
        height = x[:, 1]-opt["level_y_m"]
        candidates = pool & (radius >= opt["drop_radius_m"]) & (height > .5*dx)
        rim = main & candidates
        measured = height[rim].max()+.5*dx if rim.any() else 0.
        if not np.isclose(measured, heights[i], rtol=0, atol=1e-14):
            raise ValueError(f"Height mismatch at frame {i} in {run}")
        return labels, main, int(rim.sum())

    _, main_before, _ = check(before)
    labels, main_after, _ = check(before+1)
    removed = main_before & ~main_after
    _, _, final_rim = check(len(rows)-1)
    end = tr.data["x"][-1, :tr.nf]
    below = end[:, 1] < floor_y
    overflow = np.zeros(tr.nf, dtype=bool)
    for frame in tr.data["x"]:
        x = frame[:tr.nf]
        overflow |= (x[:, 1] > opt["rim_y_m"]) & (x[:, 0]**2+x[:, 2]**2 > opt["cup_radius_m"]**2)
    return dict(arm=case["arm_id"], peak_s=tr.t[peak], peak_m=heights[peak],
                largest_step_from_s=tr.t[before], largest_step_to_s=tr.t[before+1],
                height_before_m=heights[before], height_after_m=heights[before+1],
                detached_from_main=int(removed.sum()), detached_pool_ids=int((removed & pool).sum()),
                largest_new_group=int(np.bincount(labels[removed]).max(initial=0)),
                first_empty_rim_after_peak_s=tr.t[peak+vanished[0]] if len(vanished) else None,
                final_rim_ids=final_rim, final_below_floor_y_ids=int(below.sum()),
                below_after_overflow_ids=int((below & overflow).sum()),
                final_outside_radius_ids=int((np.hypot(end[:, 0], end[:, 2]) > opt["cup_radius_m"]).sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    results = [inspect_crown(run) for run in args.runs]
    with args.out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
