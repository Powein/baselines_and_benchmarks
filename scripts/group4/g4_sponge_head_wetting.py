"""Measure wetting and follow detached liquid on the material head at stored frames."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from sphbench.io import read_json
from sphbench.probes import components
from sphbench.probes_group4 import outer_sample_ids
from sphbench.probes_group3 import _skin_faces
from sphbench.trajectory import Trajectory


def head_wetting(run, stride, interval_ms=None):
    tr = Trajectory(run/"standard_trajectory")
    case = read_json(run/"case_bundle/case.json")
    duck = next(g for g in case["groups"] if g["name"] == "duck")
    tri = tr.data["tri"]
    is_duck = tr.data["body_id"][tri[:,0]] == duck["id"]
    skin = tri[is_duck]
    center = tr.data["x_ref"][skin].mean(axis=1)
    # Select the same material patch if the receiving basin and duck are elevated together.
    floor_y = case["probes"]["duck_motion"]["floor_y_m"]
    head = skin[(center[:,1] > floor_y+.00245) & (center[:,0] > .0002)]
    other = tri[~is_duck]
    dx = case["physics"]["diameter"]
    lip = case["probes"]["sponge_squeeze"]["well_lip_y_m"]
    frames = outer_sample_ids(tr, stride, None if interval_ms is None else interval_ms/1000)
    previous = []
    output = run/"duck_head_wetting.csv"
    with output.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["t_s","near_head_kg","isolated_head_drop_count","isolated_head_kg","longest_continuous_s"])
        for j in frames:
            f = tr.frame(tr.outer[j])
            ids = np.flatnonzero(f.active_fluid)
            x, mass = f.x[ids], tr.data["mass"][ids]
            near = _skin_faces(x, cKDTree(x), f.x[head], 1.25*dx) >= 0
            drops = []
            if np.any(near):
                _, labels = components(x, dx)
                above = np.setdiff1d(labels[near], labels[x[:,1] <= lip])
                for label in above:
                    local = np.flatnonzero(labels == label)
                    if len(local) < 3 or np.ptp(x[local],axis=0).max() > .003:
                        continue
                    points = x[local]
                    # A bead resting on the apron or another solid is ambiguous.
                    if np.any(_skin_faces(points,cKDTree(points),f.x[other],1.25*dx) >= 0):
                        continue
                    key = set(ids[local])
                    start = min((t for old,t in previous if 2*len(key & old) >= max(len(key),len(old))),
                                default=f.t_s)
                    drops.append((key,start))
            matches = [particle for key,_ in drops for particle in key]
            writer.writerow([f.t_s,mass[near].sum(),len(drops),tr.data["mass"][matches].sum() if matches else 0.,
                             max((f.t_s - start for _,start in drops), default=0.)])
            previous = drops
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("run", type=Path)
    cli.add_argument("--stride", type=int, default=5)
    cli.add_argument("--interval-ms", type=float, help="sample actual outer endpoints at a uniform physical interval")
    args = cli.parse_args()
    if args.stride < 1:
        cli.error("--stride must be positive")
    print(head_wetting(args.run.resolve(), args.stride, args.interval_ms))
