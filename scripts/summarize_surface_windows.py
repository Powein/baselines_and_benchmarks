"""Pair audited CPU probes with the same physical intervals in the Phase 2R-1 archive."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import ConvexHull, cKDTree

from sphbench.io import csv_rows, fingerprint, read_json, sha256
from sphbench.trajectory import Trajectory


VARIANTS = ("before", "cutoff", "short")


def radial_density(centered_dx):
    edges = np.arange(36) * 0.2
    counts, _ = np.histogram(np.linalg.norm(centered_dx, axis=1), bins=edges)
    shell_volumes = (4 * np.pi / 3) * np.diff(edges**3)
    return edges, counts / shell_volumes


def native_work(run, case, begin, end):
    """Count attempts between physical endpoints, including stage-crossing windows."""
    offset = 0.0
    rejected = 0
    newton = []
    checked_keys = (
        "surface_support_ratio", "surface_smoothing", "surface_area_scale", "surface_tension",
        "repulsion_modulus", "newton_tol", "max_newton",
    )
    for stage in case["stages"]:
        job = run / "native_raw" / stage["name"]
        lines = (job / "physics.ini").read_text().splitlines()
        ini = dict(line.split("=", 1) for line in lines if "=" in line)
        for key in checked_keys:
            if float(ini[key]) != case["physics"][key]:
                raise ValueError(f"Exported {key} differs from the case in {job}")

        local_begin = begin - offset - 1e-12
        local_end = end - offset + 1e-12
        for step in csv_rows(job / "steps.csv"):
            if local_begin <= float(step["time_start_s"]) and float(step["time_end_s"]) <= local_end:
                newton.append(int(step["newton_count"]))
        for step in csv_rows(job / "rejections.csv"):
            if local_begin <= float(step["time_start_s"]) and float(step["attempt_end_s"]) <= local_end:
                rejected += 1
        offset += stage["duration_s"]
    if not newton:
        raise ValueError(f"No accepted segments in the requested window at {run}")
    return dict(accepted=len(newton), rejected=rejected, newton_median=np.median(newton))


def sample(run, begin, end, variant, start_ms, end_ms, reservoir_zero, tube_zero):
    tr = Trajectory(run / "standard_trajectory")
    case = read_json(run / "case_bundle/case.json")
    phy = case["physics"]
    times = tr.t
    in_window = (times >= begin - 1e-12) & (times <= end + 1e-12)
    ids = np.flatnonzero(tr.data["outer"].astype(bool) & in_window)
    if len(ids) < 2 or not np.allclose(times[ids[[0, -1]]], [begin, end], rtol=0, atol=1e-12):
        raise ValueError(f"Window is missing an actual outer endpoint: {run}")
    metrics = list(csv_rows(run / "metrics.csv"))
    last = metrics[ids[-1]]
    frame = tr.frame(ids[-1])
    x = frame.x[:tr.nf]
    nn = cKDTree(x).query(x, k=2)[0][:, 1] / phy["diameter"]
    rho = frame.rho[:tr.nf]
    audit = read_json(run / "audit.json")
    if not (audit["passed"] and audit["mass_budget_passed"]):
        raise ValueError(f"Missing geometry or mass certificate: {run}")
    out = dict(
        case=case["case_id"], arm=case["arm_id"], begin_ms=start_ms, end_ms=end_ms, variant=variant,
        repulsion_cutoff_ratio=0.8 if variant == "before" else 1.0,
        surface_support_ratio=phy["surface_support_ratio"], surface_area_scale=phy["surface_area_scale"],
        nn_p05_dx=np.percentile(nn, 5), nn_median_dx=np.median(nn),
        rho_above_rest_pct=100 * np.mean(rho > phy["rho0"]), max_mass_error_kg=audit["mass_balance_error_kg"],
    )
    out.update(native_work(run, case, begin, end))
    for key in ("fluid_solid_hits", "solid_solid_hits", "tet_segment_failures"):
        out[key] = sum(r[key] for r in audit["stages"])
    if "cube" in case["probes"]:
        mass = tr.data["mass"][:tr.nf]
        centered = x - np.average(x, axis=0, weights=mass)
        equivalent_radius = (3 * mass.sum() / (4 * np.pi * phy["rho0"])) ** (1 / 3)
        shell = np.linalg.norm(centered, axis=1) >= 0.8 * equivalent_radius
        out["outer_shell_nn_median_dx"] = np.median(nn[shell])
        edges, density = radial_density(centered / phy["diameter"])
        interior = density[(edges[:-1] >= 2.0) & (edges[1:] <= 5.6 + 1e-12)]
        out["radial_shell_count_cv"] = np.std(interior) / np.mean(interior)
        for key in (
            "central_virial_pressure_Pa", "virial_compression_Pa", "virial_surface_Pa",
            "virial_repulsion_Pa", "laplace_pressure_Pa", "sphericity",
        ):
            out[key] = float(last[key])
        tail_begin = end - 0.25 * (end - begin) - 1e-12
        tail = [float(metrics[i]["central_virial_pressure_Pa"]) for i in ids if times[i] >= tail_begin]
        out.update(tail_pressure_mean_Pa=np.mean(tail), tail_pressure_sd_Pa=np.std(tail))
    if "sessile" in case["probes"]:
        out.update(
            apparent_angle_deg=last["apparent_angle_deg"], ba_angle_deg=last["ba_apparent_angle_deg"],
            height_dx=float(last["drop_height_m"]) / phy["diameter"], min_wall_dx=last["y_min_over_dx"],
        )
    if "capillary" in case["probes"]:
        out.update(
            reservoir_shift_mm=1000 * (float(last["reservoir_level_m"]) - reservoir_zero),
            meniscus_mm=1000 * float(last["meniscus_wall_minus_center_m"]), rise_mm=1000 * float(last["rise_m"]),
            tube_mass_change_mg=1e6 * (float(last["tube_liquid_mass_kg"]) - tube_zero),
        )
    if "coating_swap" in case["probes"]:
        accepted_ids = np.flatnonzero(in_window)
        connected = np.array([int(metrics[i]["bridge_connected"]) for i in accepted_ids])
        spanning = np.flatnonzero(connected)
        if len(spanning) and spanning[-1] + 1 < len(connected):
            last_spanning = spanning[-1]
            window_ms = start_ms + 1000 * (times[accepted_ids] - begin)
            out["last_connected_ms"] = window_ms[last_spanning]
            out["first_separated_ms"] = window_ms[last_spanning + 1]
        out.update(
            bridge_at_end=connected[-1], upper_fraction=last["upper_transfer_fraction"],
            fluid_height_mm=1000 * np.ptp(x[:, 1]), components=last["components"],
        )
    return out


def reservoir_inventory(base, run, variant, physical_ms):
    """Flat-level volume equivalent outside the bore, using the exported polygonal walls."""
    tr = Trajectory(base / "standard_trajectory")
    case = read_json(base / "case_bundle/case.json")

    def vertices(group):
        mesh, = (item for item in case["groups"] if item["name"] == group)
        start = mesh["start"]
        return tr.data["x_ref"][start:start + mesh["count"]]

    cup, tube = vertices("cup"), vertices("tube")
    cup_area = ConvexHull(cup[:, [0, 2]]).volume
    outside_area = cup_area - ConvexHull(tube[:, [0, 2]]).volume
    bottom, entrance = cup[:, 1].min(), tube[:, 1].min()
    initial = next(csv_rows(base / "metrics.csv"))
    h0 = float(initial["reservoir_level_m"])
    # All mass beneath the open inlet is part of the exterior inventory.
    initial_capacity = cup_area * (entrance - bottom) + outside_area * (h0 - entrance)
    rho = case["physics"]["rho0"]
    initial_inside = float(initial["tube_liquid_mass_kg"])
    initial_exterior = (float(initial["active_mass_kg"]) - initial_inside) / rho
    if run == base:
        latest, = (r for r in csv_rows(base / "metrics.csv") if abs(1000 * float(r["t_s"]) - physical_ms) < 1e-8)
    else:
        latest = list(csv_rows(run / "metrics.csv"))[-1]
    exchange = (initial_inside - float(latest["tube_liquid_mass_kg"])) / rho / outside_area
    initial_offset = (initial_exterior - initial_capacity) / outside_area
    predicted = exchange + initial_offset
    observed = float(latest["reservoir_level_m"]) - h0
    return dict(
        arm=case["arm_id"], variant=variant, endpoint_ms=physical_ms, outer_area_mm2=outside_area * 1e6,
        initial_exterior_capacity_uL=initial_capacity * 1e9, initial_exterior_liquid_uL=initial_exterior * 1e9,
        transfer_only_mm=1000 * exchange, initial_offset_mm=1000 * initial_offset,
        predicted_mm=1000 * predicted, observed_mm=1000 * observed, observed_minus_predicted_mm=1000 * (observed - predicted),
    )


def drop_figure(runs, out):
    fig, axes = plt.subplots(2, 3, figsize=(9, 5.5), height_ratios=(1.5, 1), layout="constrained")
    peak = 0.0
    for j, (variant, run) in enumerate(runs):
        tr = Trajectory(run / "standard_trajectory")
        x = tr.frame(-1).x[:tr.nf].copy()
        dx = read_json(run / "case_bundle/case.json")["physics"]["diameter"]
        mass = tr.data["mass"][:tr.nf]
        x = (x - np.average(x, axis=0, weights=mass)) / dx
        mask = abs(x[:, 2]) <= 0.5
        ax = axes[0, j]
        ax.scatter(x[mask, 0], x[mask, 1], s=16, c="#215577", linewidths=0)
        ax.set(xlim=(-7, 7), ylim=(-7, 7), aspect="equal", title=variant, xlabel="x / dx")
        if j == 0:
            ax.set_ylabel("y / dx")
        # Divide shell count by shell volume; omit tiny, sparsely sampled central bins.
        bins, density = radial_density(x)
        peak = max(peak, density[bins[:-1] >= 2.0].max())
        ax = axes[1, j]
        ax.stairs(density, bins, color="#ae5538")
        ax.set(xlim=(2, 7), xlabel="radius / dx")
        if j == 0:
            ax.set_ylabel("centres / dx³")
    for ax in axes[1]:
        ax.set_ylim(0, 1.06 * peak)
    fig.savefig(out, dpi=150)
    plt.close(fig)


def write_rows(path, rows):
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf8") as dest:
        writer = csv.DictWriter(dest, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("windows", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    sources = {}
    for manifest in args.archive.glob("g1_*/comparison_manifest.json"):
        for row in read_json(manifest)["runs"]:
            run = (manifest.parent / row["path"]).resolve()
            if fingerprint(read_json(run / "case_bundle/case.json")) != row["case_sha256"]:
                raise ValueError(f"Unexpected archived input at {run}")
            sources[run.name] = run

    rows, reservoir = [], []
    comparisons, drops = {}, {}
    for meta_path in sorted(args.windows.glob("*/run_meta.json")):
        meta = read_json(meta_path)
        variant = meta["variant"]
        if variant not in VARIANTS[1:]:
            continue
        run = meta_path.parent
        base = sources[meta["source"]]
        if sha256(base / "case_bundle/case.json") != meta["source_case_sha256"]:
            raise ValueError(f"Probe and archive input hashes disagree at {run}")
        begin, end = meta["begin_ms"], meta["end_ms"]
        first = next(csv_rows(base / "metrics.csv"))
        zero = [float(first.get(k, 0)) for k in ("reservoir_level_m", "tube_liquid_mass_kg")]
        window = (base, begin, end)
        if window not in comparisons:
            reference = sample(base, begin / 1000, end / 1000, "before", begin, end, *zero)
            reference.update(source_run=base.name, checkpoint=meta["checkpoint"])
            rows.append(reference)
            comparisons[window] = set()
            if reference["case"] == "g1_capillary_tube":
                final_ms = 1000 * read_json(base / "summary.json")["final_time_s"]
                reservoir.append(reservoir_inventory(base, base, "before", end))
                if not np.isclose(final_ms, end, rtol=0, atol=1e-8):
                    reservoir.append(reservoir_inventory(base, base, "before", final_ms))
        if variant in comparisons[window]:
            raise ValueError(f"Duplicate {variant} probe for {window}")
        comparisons[window].add(variant)
        candidate = sample(run, 0.0, (end - begin) / 1000, variant, begin, end, *zero)
        candidate.update(source_run=meta["source"], checkpoint=meta["checkpoint"])
        rows.append(candidate)
        if candidate["case"] == "g1_capillary_tube":
            reservoir.append(reservoir_inventory(base, run, variant, end))
        if candidate["case"] == "g1_cube_to_sphere" and candidate["arm"] == "standard":
            drops["before"] = base
            drops[variant] = run

    if not rows:
        raise ValueError(f"No candidate windows found in {args.windows}")
    for window, measured in comparisons.items():
        if measured != set(VARIANTS[1:]):
            raise ValueError(f"Missing paired candidate for {window}")
    rows.sort(key=lambda r: (r["case"], r["arm"], r["begin_ms"], VARIANTS.index(r["variant"])))
    args.out.mkdir(parents=True, exist_ok=True)
    write_rows(args.out / "windows.csv", rows)
    if reservoir:
        write_rows(args.out / "reservoir_inventory.csv", reservoir)
    if drops:
        titles = ("Phase 2R-1", "A   rc = dx", "B   rc = dx, R = 2.5 dx")
        drop_figure([(title, drops[v]) for title, v in zip(titles, VARIANTS)], args.out / "free_drop.png")


if __name__ == "__main__":
    main()
