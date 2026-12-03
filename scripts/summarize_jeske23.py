"""Summarize the measured outer clocks, provenance and decoded comparison videos."""
import argparse
import csv
import os
from pathlib import Path

import imageio_ffmpeg
import numpy as np
from scipy.spatial import ConvexHull

from sphbench.io import csv_rows, read_json, save_json, sha256
from sphbench.probes import components
from sphbench.trajectory import Trajectory


FIELDS = {
    "jeske_covered_sphere": ("equator_wet_fraction", "lower_wet_fraction", "lower_shell_azimuth_fraction",
                             "min_shell_azimuth_fraction", "central_tail_band_fraction"),
    "jeske_fluid_chain": ("sheet_width_m", "first_z_leaf", "orthogonal_x_leaf", "orthogonal_depth_m"),
    "jeske_water_bell": ("annulus_radius_m", "lower_annulus_radius_m", "annulus_return_fraction", "lower_annulus_depth_m"),
    "jeske_sessile_calibration": ("apparent_angle_deg", "spread_radius_m", "drop_height_m", "y_min_over_dx"),
}


def relative(path, output):
    return Path(os.path.relpath(path, output)).as_posix()


def connected_sphere_tail(rel, radii, labels, radius, dx):
    upper = labels[(rel[:, 1] > .5*radius) & (np.abs(radii-radius) <= 2*dx)]
    lower = labels[(rel[:, 1] < -1.6*radius) & (np.hypot(rel[:, 0], rel[:, 2]) < .45*radius)]
    return bool(np.intersect1d(upper, lower).size)


def sphere_interior(run, case):
    tr = Trajectory(run/"standard_trajectory")
    opt = case["probes"]["sphere"]
    group = next(g for g in case["groups"] if g["name"] == opt["body"])
    vertices = tr.data["x_ref"][group["start"]:group["start"]+group["count"]]
    planes = ConvexHull(vertices).equations
    tolerance = 1e-6*tr.info["dx_m"]
    hits, deepest = 0, 0.
    connected_tail = []
    for i in tr.outer:
        frame = tr.frame(i)
        points = frame.x[:tr.nf][frame.active_fluid]
        rel = points-opt["center_m"]
        radii = np.linalg.norm(rel, axis=1)
        radius, dx = opt["radius_m"], tr.info["dx_m"]
        interior = points[radii < radius]
        if len(interior):
            depths = -np.max(interior @ planes[:, :3].T + planes[:, 3], axis=1)
            hits += int(np.sum(depths > tolerance))
            deepest = max(deepest, float(np.max(depths)))
        if frame.t_s >= .8*tr.t[-1]-1e-12:
            _, labels = components(points, dx)
            connected_tail.append(connected_sphere_tail(rel, radii, labels, radius, dx))
    return dict(sphere_interior_particle_frames=hits, deepest_sphere_interior_m=deepest, tolerance_m=tolerance,
                connected_tail_endpoints=sum(connected_tail), tested_tail_endpoints=len(connected_tail))


def bell_cross_section(points, radial, main, y, dx):
    ring = radial[main & (np.abs(points[:, 1]-y) <= 2*dx)]
    return dict(y_m=y, half_band_m=2*dx, count=len(ring), axis_count_within_dx=int(np.sum(ring <= dx)),
                radial_p05_m=float(np.percentile(ring, 5)) if len(ring) else None,
                radial_median_m=float(np.median(ring)) if len(ring) else None)


def downstream_bell_section(run, case):
    tr = Trajectory(run/"standard_trajectory")
    dx = tr.info["dx_m"]
    a = case["probes"]["opposed_bell"]["jet_radius_m"]
    stations = []
    for fraction in (.8, .9, 1.):
        target = tr.t[-1]*fraction
        index = tr.outer[np.argmin(np.abs(tr.t[tr.outer]-target))]
        if abs(tr.t[index]-target) > 1e-12:
            raise ValueError(f"Missing downstream measurement endpoint at {target:g} s")
        frame = tr.frame(index)
        points = frame.x[:tr.nf][frame.active_fluid]
        radial = np.hypot(points[:, 0], points[:, 2])
        _, labels = components(points, dx)
        impact = (radial < 1.2*a) & (abs(points[:, 1]) < a)
        if not impact.any():
            continue
        main = np.bincount(labels[impact]).argmax()
        stations.append(dict(time_s=frame.t_s, **bell_cross_section(points, radial, labels == main, -.09, dx)))
    return stations


def summarize(run, output):
    s = read_json(run/"summary.json")
    m = read_json(run/"run_meta.json")
    if m["status"] != "completed" or s["status"] != "completed":
        raise ValueError(f"Expected a completed run: {run}")
    case = read_json(run/"case_bundle/case.json")
    rows = [r for r in csv_rows(run/"metrics.csv") if r["outer"] == "1"]
    times = np.array([float(r["t_s"]) for r in rows])
    tail = times >= .8 * times[-1] - 1e-12
    info = {k: s[k] for k in ("case", "arm", "solver", "resolution", "final_time_s", "wall_time_s")}
    info.update(outer_endpoints=len(rows), tail_endpoints=int(tail.sum()),
                max_sampled_active=max(int(r["active_liquid"]) for r in rows), run=relative(run, output),
                case_sha256=m["case_sha256"], solver_sha256=m["solver_version"]["executable_sha256"],
                benchmark_version=m["benchmark_version"], metrics_sha256=sha256(run/"metrics.csv"))
    counts = run/"native_raw/native_counts.json"
    if counts.is_file():
        info["worker_sha256"] = m["solver_version"]["worker_sha256"]
        info["emission_events"] = read_json(counts)["observed_births"]
        info["native_rest_mass_kg"] = read_json(run/"native_raw/effective.json")["particle_mass_kg"]
    elif "spawned_particles" in s:
        info["emission_events"] = s["spawned_particles"]
        info["boundary_exits"] = s["despawned_particles"]
        info["mass_balance_error_kg"] = s["mass_balance_error_kg"]
    if s["case"] == "jeske_covered_sphere":
        info.update(sphere_interior(run, case))
    if s["case"] == "jeske_water_bell_deep":
        info["downstream_section"] = downstream_bell_section(run, case)
    windows = []
    for field in FIELDS[s["case"].removesuffix("_deep")]:
        values = np.array([float(r[field]) if r[field] else np.nan for r in rows])
        finite = np.isfinite(values)
        sample = values[tail & finite]
        window = {k: info[k] for k in ("case", "arm", "solver", "resolution")}
        window.update(metric=field, peak=float(values[finite].max()) if finite.any() else None,
                      final=float(values[-1]) if finite[-1] else None,
                      tail_available=len(sample), tail_total=int(tail.sum()),
                      tail_min=float(sample.min()) if len(sample) else None,
                      tail_median=float(np.median(sample)) if len(sample) else None,
                      tail_max=float(sample.max()) if len(sample) else None)
        windows.append(window)
    return info, windows


def verify_movie(folder, output):
    playback = read_json(folder/"playback.json")
    video = folder/playback["video"]
    frames = imageio_ffmpeg.read_frames(str(video))
    try:
        meta = next(frames)
        count = sum(1 for _ in frames)
    finally:
        frames.close()
    clock = playback["time_s"]
    comparison = read_json(folder/"comparison_manifest.json")
    endpoints = [read_json(folder/r["path"]/"summary.json")["final_time_s"] for r in comparison["runs"]]
    if (count != len(clock) or meta["fps"] != playback["fps"] or not np.all(np.diff(clock) > 0)
            or clock[0] != 0. or not np.allclose(endpoints, clock[-1], rtol=1.e-12, atol=1.e-14)):
        raise ValueError(f"Decoded movie differs from physical clock: {video}")
    return dict(video=relative(video, output), sha256=sha256(video), frames=count, fps=meta["fps"],
                pixel_size=meta["size"], start_s=clock[0], end_s=clock[-1], bounds_m=playback["bounds_m"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparisons", nargs="+", type=Path, required=True)
    parser.add_argument("--extra-runs", nargs="*", type=Path, default=[])
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    runs, movies = [], []
    for comparison in args.comparisons:
        manifest = read_json(comparison/"comparison_manifest.json")
        runs.extend((comparison/r["path"]).resolve() for r in manifest["runs"])
        movies.append(verify_movie(comparison, out))
    evidence, windows = [], []
    for run in dict.fromkeys([*runs, *(p.resolve() for p in args.extra_runs)]):
        info, samples = summarize(run, out)
        evidence.append(info)
        windows.extend(samples)
    save_json(out/"run_index.json", dict(runs=evidence, decoded_comparisons=movies))
    with (out/"windows.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(windows[0]))
        writer.writeheader()
        writer.writerows(windows)


if __name__ == "__main__":
    main()
