"""Validate paired 36 ms cube trajectories, timestep control and pressure check before export."""
import argparse
import csv
from pathlib import Path
import shutil

import imageio_ffmpeg
from matplotlib.figure import Figure
import numpy as np

from sphbench.io import csv_rows, fingerprint, read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps, validate
from sphbench.trajectory import Trajectory


CPU = "probst24_free"
GPU = "sphipc_cuda"
LEVELS = ("base", "standard")
ARMS = ("standard", "no_surface_tension")


def plot(rows, laplace, fixed, out):
    fig = Figure(figsize=(10, 5.8), layout="constrained")
    axes = fig.subplots(2, 2, sharex=True, sharey="row")
    for j, level in enumerate(LEVELS):
        axes[0, j].set_title(("1,000 particles   ·   Δt = 0.25 ms", "4,096 particles   ·   Δt = 0.125 ms")[j])
        for solver, parts, label, color, style in [(GPU, None, "SPHandIPC", "#264d93", "-"),
                                                   (CPU, 1, "Probst subset", "#008076", "-"),
                                                   (CPU, 2, "Probst subset, Δt/2", "#be5217", "--")]:
            series = [r for r in rows if r["solver"] == solver and r["resolution"] == level
                      and r["arm"] == "standard" and r["substeps"] == parts]
            for axis, field in zip(axes[:, j], ("sphericity", "peak_speed_m_s")):
                axis.plot([r["t_s"]*1.e3 for r in series], [r[field] for r in series],
                          c=color, ls=style, lw=1.6, label=label)
        axes[1, j].set_xlabel("Physical time (ms)")
    axes[0, 0].set_ylabel("Hull sphericity")
    axes[1, 0].set_ylabel("Peak particle speed (m/s)")
    for ax in axes.flat:
        ax.grid(alpha=.17)
        ax.set_xticks(range(0, 37, 6))
        ax.set_xlim(0, 36)
    axes[0, 0].legend(frameon=False, fontsize=9, loc="lower right")
    fig.suptitle("Free cube relaxation   ·   γ = 0.072 N/m", fontsize=15)
    fig.savefig(out/"cube.png", dpi=145)

    fig = Figure(figsize=(12.4, 3.9), layout="constrained")
    axes = fig.subplots(1, 3, sharey=True)
    for j, key in enumerate(("h_um", "n")):
        data = [r for r in laplace if int(r[key]) == (250, 515)[j] and float(r["tol_p"]) == .0001]
        if len(data) != 3:
            raise ValueError("Missing pressure sweep")
        r = np.linspace(.66, 2.05)
        ax = axes[j]
        ax.plot(r, .144e3/r, c="#264d93", label="Young–Laplace")
        ax.errorbar([float(row["radius_mm"]) for row in data],
                    [float(row["tail_mean_Pa"]) for row in data],
                    [float(row["tail_std_Pa"]) for row in data],
                    fmt="o", color="#b84d18", capsize=4, label="Probst subset ± 1 SD")
        ax.set_xlabel("Rest-volume radius (mm)")
        ax.set_title(("Fixed spacing   ·   h = 250 μm", "Fixed particle count   ·   N = 515")[j])
        ax.grid(alpha=.18)
    axes[0].set_ylabel("Mean particle pressure (Pa)")
    axes[0].legend(frameon=False, loc="upper right", fontsize=9)
    axes[2].axhline(115.2, c="#264d93")
    axes[2].errorbar(range(3), [float(row["tail_mean_Pa"]) for row in fixed],
                     [float(row["tail_std_Pa"]) for row in fixed], fmt="o", color="#b84d18", capsize=4)
    axes[2].set_xticks(range(3), [row["n"] for row in fixed])
    axes[2].set_xlim(-.45, 2.45)
    axes[2].set_title("Fixed radius   ·   R = 1.25 mm")
    axes[2].set_xlabel("Particle count")
    axes[2].grid(alpha=.18)
    fig.suptitle("Spherical lattice droplets   ·   final 20% of each run", fontsize=14)
    fig.savefig(out/"laplace.png", dpi=145)


def validate_sweep(folder, binary, fixed=False):
    if read_json(folder/"version.json")["executable_sha256"] != binary:
        raise ValueError("Pressure sweep used different executable")
    rows = list(csv_rows(folder/"laplace.csv"))
    if len(rows) != (3 if fixed else 6):
        raise ValueError("Incomplete pressure check")
    for row in rows:
        suffix = "_tight" if float(row["tol_p"]) < 1e-4 else ""
        label = "r1250" if fixed else f"h{row['h_um']}"
        work = folder/f"{label}_n{row['n']}{suffix}"
        if sha256(work/"steps.csv") != row["steps_sha256"] or sha256(work/"initial.bin") != row["initial_sha256"]:
            raise ValueError(f"Wrong pressure input or history at {work}")
        log = np.genfromtxt(work/"steps.csv", names=True, delimiter=",")
        if len(log) != (576 if fixed else 300):
            raise ValueError(f"Wrong pressure history length at {work}")
        tail = log["mean_pressure_Pa"][4*len(log)//5:]
        radius = float(row["h_um"])*1.e-6*(3*int(row["n"])/(4*np.pi))**(1/3)
        np.testing.assert_allclose([float(row["tail_mean_Pa"]), float(row["tail_std_Pa"]),
                                    float(row["target_Pa"]), float(row["relative_error"])],
                                   [tail.mean(), tail.std(), .144/radius, tail.mean()*radius/.144-1], atol=1e-10)
        if fixed:
            np.testing.assert_allclose([radius, float(row["dt_s"]), float(row["duration_s"])],
                                       [.00125, .0000625, .036], rtol=1e-12, atol=0)
    return rows


def collect(base, standard, half, sweep, fixed, out):
    batches = dict(zip(LEVELS, [base, standard]))
    videos, runs, hashes, binaries = {}, [], {}, {}
    for level, batch in batches.items():
        suite = read_json(batch/"suite_manifest.json")
        gallery = read_json(batch/"compare/comparison_manifest.json")
        if (suite["status"] not in ("completed", "verified") or suite["definition"]["case_id"] != "g1_cube_to_sphere"
                or suite["definition"]["resolution"] != level or gallery["omitted_arms"] or gallery["omitted_solvers"]
                or len(gallery["runs"]) != 4):
            raise ValueError(f"Expected both solvers and both arms at {level}")
        for item in gallery["runs"]:
            run = (batch/"compare"/item["path"]).resolve()
            if (fingerprint(validate(batch/"bundles"/item["arm"])) != item["case_sha256"]
                    or fingerprint(validate(run/"case_bundle")) != item["case_sha256"]
                    or read_json(run/"run_meta.json")["solver"] != item["solver"]):
                raise ValueError(f"Wrong input at {run}")
            runs.append(run)
        video = batch/"compare"/gallery["video"]
        n, duration = imageio_ffmpeg.count_frames_and_secs(str(video))
        if n != 120 or abs(duration-5) > .05:
            raise ValueError(f"Incomplete video at {video}")
        videos[level] = dict(sha256=sha256(video), frames=n, seconds=duration)
    rows, records, seen = [], [], set()
    for run in runs + half:
        bundle = run/"case_bundle"
        m = validate(bundle)
        meta, summary = read_json(run/"run_meta.json"), read_json(run/"summary.json")
        level, arm, solver = m["resolution"], m["arm_id"], meta["solver"]
        version = meta["solver_version"]
        binary = version["executable_sha256"]
        key = level + "/" + arm
        if (meta["status"] != "completed" or summary["status"] != "completed"
                or m["case_id"] != "g1_cube_to_sphere" or m["stages"][0]["duration_s"] != .036
                or summary["active_liquid_mass_drift_rel"] != 0 or meta["case_sha256"] != fingerprint(m)
                or hashes.setdefault(key, fingerprint(m)) != fingerprint(m)
                or hashes.setdefault(level, m["hashes"]) != m["hashes"]
                or binaries.setdefault(solver, binary) != binary):
            raise ValueError(f"Mismatched run or input at {run}")
        tr = Trajectory(run/"standard_trajectory")
        arrays = load_arrays(bundle, m)
        dt = m["stages"][0]["dt_s"]
        steps = stage_steps(m["stages"][0])
        np.testing.assert_allclose(tr.frame(0).x, arrays["x_initial"], atol=1.e-12, rtol=0)
        np.testing.assert_allclose(tr.frame(0).v, arrays["v_initial"], atol=1.e-12, rtol=0)
        np.testing.assert_allclose(tr.t[tr.outer], np.arange(steps+1)*dt, atol=1.e-12, rtol=0)
        files = ["metrics.csv", "summary.json", "audit.json"]
        parts, diagnostics = None, None
        if solver == CPU:
            mapping = read_json(run/"native_raw/parameter_mapping.json")
            cfg = mapping["native"]
            parts = cfg["parts"]
            if (mapping["hashes"] != m["hashes"] or summary["final_central_virial_pressure_Pa"] is not None
                    or summary["final_laplace_pressure_Pa"] is not None or cfg["dt"] != dt
                    or cfg["gamma"] != m["physics"]["surface_tension"] or cfg["nu"] != m["physics"]["nu"]
                    or cfg["h"] != m["physics"]["diameter"] or cfg["rho0"] != m["physics"]["rho0"]
                    or parts != (2 if run in half else 1)):
                raise ValueError(f"Wrong SI mapping or pressure proxy at {run}")
            files.extend(["native_raw/steps.csv", "native_raw/parameter_mapping.json", "native_raw/frames.bin"])
            log = np.genfromtxt(run/"native_raw/steps.csv", names=True, delimiter=",")
            if (not np.array_equal(log["step"], np.arange(1, steps*parts+1))
                    or log["complementarity"].max() > cfg["tolP"] or log["force_scaled"].max() > cfg["tolST"]
                    or (log["compression"]+log["force_N"]).max() > .001):
                raise ValueError(f"Missing steps or excessive residuals at {run}")
            diagnostics = dict(jacobi_mean=log["jacobi"].mean(), jacobi_max=log["jacobi"].max(),
                               cg_max=log["cg"].max(), peak_complementarity=log["complementarity"].max(),
                               peak_scaled_force=log["force_scaled"].max(), peak_cfl=log["cfl"].max(),
                               peak_rho_ratio=log["max_density_ratio"].max(),
                               peak_momentum_kg_m_s=log["momentum_kg_m_s"].max(),
                               final_mean_pressure_Pa=log["mean_pressure_Pa"][-1],
                               native=cfg, source_sha256=version["source_sha256"],
                               compiler=version["compiler"], flags=version["flags"], threads=version["threads"])
        elif solver == GPU:
            audit = read_json(run/"audit.json")
            if not audit["passed"] or not audit["mass_budget_passed"]:
                raise ValueError(f"Native audit failed at {run}")
        else:
            raise ValueError(f"Unknown solver: {solver}")
        if (level, solver, parts, arm) in seen:
            raise ValueError(f"Duplicate run at {run}")
        seen.add((level, solver, parts, arm))
        fields = dict(resolution=level, arm=arm, solver=solver, substeps=parts)
        series = []
        for i, row in enumerate(csv_rows(run/"metrics.csv")):
            if not int(row["outer"]):
                continue
            k = len(series)
            if i != tr.outer[k] or abs(float(row["t_s"])-k*dt) > 1.e-12:
                raise ValueError(f"Unsynchronized clock at {run}")
            if arm == ARMS[1]:
                np.testing.assert_allclose(tr.frame(i).x, tr.frame(0).x, atol=1.e-13, rtol=0)
            stats = log[k*parts-1] if k and parts else None
            series.append(dict(**fields, t_s=k*dt, sphericity=float(row["sphericity"]),
                               peak_speed_m_s=float(row["max_speed_m_s"]), kinetic_J=float(row["kinetic_energy_J"]),
                               mean_projected_pressure_Pa=stats["mean_pressure_Pa"] if stats is not None else None,
                               mass_kg=float(row["active_mass_kg"])))
        if len(series) != steps+1:
            raise ValueError(f"Missing diagnostics at {run}")
        rows.extend(series)
        records.append(dict(**fields, id=run.name, particles=tr.nf, outer_frames=steps,
                            final_sphericity=series[-1]["sphericity"], peak_speed_m_s=summary["max_speed_m_s"],
                            first_crossing_095_s=next((r["t_s"] for r in series if r["sphericity"] >= .95), None),
                            wall_time_s=summary["wall_time_s"], peak_ram_mib=summary["peak_ram_mib"],
                            peak_vram_mib=summary["peak_vram_mib"], diagnostics=diagnostics,
                            source=version.get("git_commit"), adapter_sha256=version.get("adapter_sha256"),
                            sha256={name:sha256(run/name) for name in files}))
    expected = {(level, solver, parts, arm) for level in LEVELS for arm in ARMS
                for solver, parts in [(CPU, 1), (GPU, None)]} | {(level, CPU, 2, ARMS[0]) for level in LEVELS}
    if seen != expected:
        raise ValueError("Incomplete controlled set")
    laplace = validate_sweep(sweep, binaries[CPU])
    fixed_rows = validate_sweep(fixed, binaries[CPU], fixed=True)
    out.mkdir(parents=True, exist_ok=True)
    with (out/"curves.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for level, batch in batches.items():
        for name in ("comparison_table.csv", "comparison_keyframes.png"):
            shutil.copyfile(batch/"compare"/name, out/(level+"_"+name))
    shutil.copyfile(sweep/"laplace.csv", out/"laplace.csv")
    shutil.copyfile(fixed/"laplace.csv", out/"fixed_radius.csv")
    plot(rows, laplace, fixed_rows, out)
    save_json(out/"index.json", dict(batches={k:v.name for k,v in batches.items()}, inputs=hashes,
                                      binaries=binaries, runs=records, videos=videos))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path, help="comparison batch")
    parser.add_argument("standard", type=Path, help="comparison batch")
    parser.add_argument("half", type=Path, nargs=2, help="runs at half step, both levels")
    parser.add_argument("--sweep", type=Path, required=True)
    parser.add_argument("--fixed", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    collect(**vars(parser.parse_args()))
