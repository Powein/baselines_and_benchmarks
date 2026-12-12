"""Recount the owner labels independently of the floating-point mass accumulator."""
import argparse
import csv
from pathlib import Path

import numpy as np

from sphbench.io import csv_rows, read_json, sha256
from sphbench.probes_group1 import OWNERS


def recount(run):
    summary = read_json(run/"summary.json")
    labels = np.load(run/"coating_owner.npy", mmap_mode="r")
    trajectory = run/"standard_trajectory"
    times = np.load(trajectory/"t_s.npy")
    slots = read_json(run/"case_bundle/case.json")["counts"]["liquid_slots"]
    mass = np.load(trajectory/"mass.npy")[:slots]
    if (labels.shape != (len(times), slots) or not slots or not np.all(mass == mass[0])
            or labels.dtype != np.uint8 or labels.max() >= len(OWNERS)):
        raise ValueError(f"Expected a fixed inventory of equal mass with one label per slot in {run}")
    largest = 0.
    last_bridge = first_gap = None
    rows = csv_rows(run/"metrics.csv")
    for i, (row, slab) in enumerate(zip(rows, labels, strict=True)):
        counts = np.bincount(slab, minlength=len(OWNERS))
        if int(row["frame"]) != i or float(row["t_s"]) != times[i] or int(row["active_liquid"]) != slots:
            raise ValueError(f"Inconsistent frame or slot count at {i} in {run}")
        for name, n in zip(OWNERS, counts, strict=True):
            error = abs(n*mass[0]-float(row[name+"_kg"]))
            if not np.isfinite(error) or error > 1e-12*mass.sum():
                raise ValueError(f"Inconsistent mass for {name} at {i} in {run}")
            largest = max(largest, error)
        if np.any((slab & 3) == 3):
            last_bridge, first_gap = times[i], None
        elif last_bridge is not None and first_gap is None:
            first_gap = times[i]
    if first_gap is None:
        last_bridge = None
    if last_bridge != summary["break_last_connected_s"] or first_gap != summary["break_first_separated_s"]:
        raise ValueError(f"Inconsistent final bridge bracket in {run}")
    inventory = csv_rows(run/"coating_inventory.csv")
    for i, (row, k) in enumerate(zip(inventory, labels[-1], strict=True)):
        if int(row["slot"]) != i or row["owner"] != OWNERS[k] or float(row["mass_kg"]) != mass[i]:
            raise ValueError(f"Final assignment does not match slot {i} in {run}")
    return dict(arm=summary["arm"], frame_count=len(labels), slots=slots, mass_per_slot_kg=mass[0],
                max_label_mass_error_kg=largest, last_bridge_s=last_bridge, first_separated_s=first_gap,
                **{name+"_slots": n for name, n in zip(OWNERS, counts, strict=True)},
                labels_sha256=sha256(run/"coating_owner.npy"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    results = [recount(run) for run in args.runs]
    with args.out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
