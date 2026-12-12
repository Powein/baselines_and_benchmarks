"""Compare free wet and dry soft balls, fitting only the first rebound."""
import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from sphbench.io import Paths, csv_rows, save_json
from sphbench.trajectory import Trajectory

if __package__:
    from .match import check_common, measure_run
else:
    from match import check_common, measure_run


FIT = (.006, .012)
LATE = (.018, .060)
NATIVE = ("dry", "no_wetting", "thin_liquid", "thick_liquid")


def index(t, when):
    indices, = np.nonzero(np.isclose(t, when, atol=1e-12, rtol=0))
    if len(indices) != 1:
        raise ValueError(f"Need exactly one outer frame at {when} s")
    return int(indices[0])


@dataclass
class Track:
    info: dict
    tr: Trajectory
    values: np.ndarray
    gap: np.ndarray  # all accepted endpoints, including subdivisions
    mass: float
    force: np.ndarray | None
    bridge: np.ndarray | None

    @property
    def eps(self):
        return self.info.get("eps_c")

    @property
    def arm(self):
        return self.info["arm"]


def load(run, paths):
    info, values, tr, gap = measure_run(run, paths)
    stop = index(values[:, 0], LATE[1])
    n = tr.outer[stop]+1
    info.update(window_segments=int(n-1), source_duration_s=float(values[-1, 0]))
    groups = [next(g for g in tr.info["groups"] if g["name"] == name) for name in ("left", "right")]
    mass = [tr.data["mass"][g["start"]:g["start"]+g["count"]].sum() for g in groups]
    if not np.isclose(*mass, rtol=1e-12, atol=0):
        raise ValueError("Impulse comparison requires equal ball masses")
    force = bridge = None
    if tr.nf:
        rows = list(csv_rows(run/"metrics.csv"))
        if (len(rows) != len(tr.t) or any(int(r["frame"]) != i or float(r["t_s"]) != tr.t[i]
                or r["film_bridge"] not in ("0", "1") for i, r in enumerate(rows))
                or not np.allclose([float(r["axial_skin_gap_m"]) for r in rows], gap, atol=1e-12, rtol=0)):
            raise ValueError(f"Unmatched wet bridge observations in {run}")
        bridge = np.array([int(r["film_bridge"]) for r in rows[:n]])
        left, right = groups
        f = tr.data["wall_force_N"][:n, :, 0]
        force = .5*(f[:, left["id"]]-f[:, right["id"]])
        if not np.isfinite(force[1:]).all():
            raise ValueError(f"Missing accepted wall reaction in {run}")
    return Track(info, tr, values[:stop+1], gap[:n], float(mass[0]), force, bridge)


def rmse(track, target, window):
    a, b = (index(track.values[:, 0], t) for t in window)
    return float(np.sqrt(np.mean((track.values[a:b+1, 2]-target.values[a:b+1, 2])**2)))


def select(tracks):
    check_common([(tr.info, tr.values) for tr in tracks])
    native = {tr.arm: tr for tr in tracks if tr.eps is None}
    sticky = sorted((tr for tr in tracks if tr.eps is not None), key=lambda tr: tr.eps)
    if (set(native) != set(NATIVE) or len({tr.info["solver"] for tr in native.values()}) != 1
            or len(sticky) < 2 or sticky[0].eps != 0 or len({tr.eps for tr in sticky}) != len(sticky)
            or len({tr.arm for tr in tracks}) != len(tracks)
            or len({tr.info["dhat_a_m"] for tr in sticky}) != 1):
        raise ValueError("Need all four native arms, zero control and distinct positive strengths at one range")
    best = min(sticky[1:], key=lambda tr: rmse(tr, native["thin_liquid"], FIT))
    return native, sticky, best


def interval(track, start, end):
    """Axial lower bound over linear segments and inward impulse per ball."""
    a, b = (index(track.values[:, 0], t) for t in (start, end))
    i, j = track.tr.outer[[a, b]]
    v0, v1 = track.values[[a, b], 2]
    result = dict(min_gap_mm=float(track.gap[i:j+1].min()*1e3),
                  momentum_uNs=float(.5*track.mass*(v0-v1)*1e6), wall_uNs=None, bridge_fraction=None)
    if track.force is not None:
        result.update(wall_uNs=float(1e6*np.diff(track.tr.t[i:j+1]) @ track.force[i+1:j+1]),
                      bridge_fraction=float(track.bridge[i:j+1].mean()))
    return result


def summarize(track, target, best):
    t, d, v, compression = track.values.T
    a = index(t, LATE[0])
    result = dict(arm=track.arm, eps_c=track.eps, selected=int(track is best),
                  fit_rmse_m_s=rmse(track, target, FIT), late_rmse_m_s=rmse(track, target, LATE),
                  peak_compression=float(compression.max()), v18_m_s=v[a], v60_m_s=v[-1],
                  d18_mm=d[a]*1e3, d60_mm=d[-1]*1e3,
                  coast_minus_observed_mm=(d[a]+v[a]*(t[-1]-t[a])-d[-1])*1e3)
    for window in ((.010, LATE[0]), LATE):
        for name, value in interval(track, *window).items():
            result[f"{name}_{window[0]*1000:g}_{window[1]*1000:g}"] = value
    return result


def compare(runs, out, *, video=False):
    paths = Paths()
    native, sticky, best = select([load(r, paths) for r in runs])
    tracks = [native["dry"], *sticky, *(native[k] for k in NATIVE[1:])]
    rows = [summarize(track, native["thin_liquid"], best) for track in tracks]
    out.mkdir(parents=True, exist_ok=True)
    save_json(out/"runs.json", dict(fit_s=FIT, target="thin_liquid", selected_eps_c=best.eps,
                                    held_out_s=LATE, sources=[tr.info for tr in tracks]))
    with (out/"comparison_table.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (out/"curves.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["arm", "t_s", "center_distance_m", "relative_velocity_m_s", "axial_compression",
                         "axial_skin_gap_m", "film_bridge", "inward_wall_force_N"])
        for track in tracks:
            for i, values in zip(track.tr.outer, track.values):
                writer.writerow([track.arm, *values, track.gap[i],
                                 None if track.bridge is None else track.bridge[i],
                                 None if track.force is None or i == 0 else track.force[i]])
    if __package__:
        from .rebound_views import render
    else:
        from rebound_views import render
    render(native, sticky, best, out, video)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--video", action="store_true")
    args = parser.parse_args()
    compare(args.runs, args.out, video=args.video)
