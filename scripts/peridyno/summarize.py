"""Audit cube controls and archive compact, comparable trajectory diagnostics."""
import argparse
import csv
from pathlib import Path
import shutil

from matplotlib.figure import Figure
import numpy as np

from sphbench.io import csv_rows, fingerprint, read_json, save_json, sha256
from sphbench.ir import validate
from sphbench.trajectory import Trajectory


def plot(rows, destination):
    fig = Figure(figsize=(9.6, 5.6), layout="constrained")
    axes = fig.subplots(2, 2, sharex=True, sharey="row")
    colors = {0: "#688194", 6: "#00796b", 2000: "#b54a1d"}
    for col, resolution in enumerate(("base", "standard")):
        axes[0, col].set_title(("1,000 particles, 0.25 ms step", "4,096 particles, 0.125 ms step")[col])
        for gamma, color in colors.items():
            series = [r for r in rows if r["resolution"] == resolution and r["peridyno_gamma"] == gamma]
            if not series:
                continue
            clock = [float(r["t_s"])*1000 for r in series]
            axes[0, col].plot(clock, [float(r["sphericity"]) for r in series], c=color, label=f"γ = {gamma}")
            axes[1, col].plot(clock, [r["max_rho_over_rho0"] for r in series], c=color)
        axes[1, col].set_xlabel("Physical time (ms)")
    axes[0, 0].legend(ncols=3, fontsize=9, loc="lower right", frameon=False, bbox_to_anchor=(1, .12))
    axes[0, 0].set_ylabel("Hull sphericity")
    axes[1, 0].set_ylabel("Peak particle density / ρ₀")
    for ax in axes.flat:
        ax.grid(alpha=.18)
        ax.set_xticks(range(0, 37, 6))
        ax.set_xlim(0, 36)
    fig.suptitle("PeriDyno free cube   ·   native pairwise strength γ", fontsize=14)
    fig.savefig(destination, dpi=145)


def collect(base, standard, extra, out):
    batches = dict(base=base, standard=standard)
    runs, videos = [], {}
    for level, batch in batches.items():
        suite = read_json(batch/"suite_manifest.json")
        gallery = read_json(batch/"compare/comparison_manifest.json")
        if (suite["status"] not in ("completed", "verified") or suite["definition"]["case_id"] != "g1_cube_to_sphere"
                or suite["definition"]["resolution"] != level or gallery["omitted_arms"] or gallery["omitted_solvers"]):
            raise ValueError(f"Expected a complete g1_cube_to_sphere comparison at {level}")
        for item in gallery["runs"]:
            run = (batch/"compare"/item["path"]).resolve()
            if fingerprint(validate(batch/"bundles"/item["arm"])) != fingerprint(validate(run/"case_bundle")):
                raise ValueError(f"Mismatched control at {run}")
            runs.append(run)
        videos[level] = sha256(batch/"compare"/gallery["video"])
    records, rows, hashes, binaries, seen = [], [], {}, {}, set()
    for run in runs + extra:
        m = validate(run/"case_bundle")
        meta, summary = read_json(run/"run_meta.json"), read_json(run/"summary.json")
        res, arm, solver = m["resolution"], m["arm_id"], meta["solver"]
        version = meta["solver_version"]
        binary = version["executable_sha256"]
        key = res + "/" + arm
        if (meta["status"] != "completed" or summary["status"] != "completed"
                or m["case_id"] != "g1_cube_to_sphere" or m["stages"][0]["duration_s"] != .036
                or summary["active_liquid_mass_drift_rel"] != 0 or meta["case_sha256"] != fingerprint(m)
                or hashes.setdefault(key, fingerprint(m)) != fingerprint(m)
                or hashes.setdefault(res, m["hashes"]) != m["hashes"]
                or binaries.setdefault(solver, binary) != binary):
            raise ValueError(f"Mismatched run or input at {run}")
        tr = Trajectory(run/"standard_trajectory")
        np.testing.assert_allclose(tr.frame(0).x, tr.data["x_ref"], atol=3e-10, rtol=0)
        np.testing.assert_allclose(tr.t[tr.outer], np.arange(len(tr.outer))*m["stages"][0]["dt_s"], atol=1e-12, rtol=0)
        np.testing.assert_allclose(tr.t[-1], .036, atol=1e-12, rtol=0)
        mapping = None
        if solver == "peridyno_liu26":
            mapping = read_json(run/"native_raw/parameter_mapping.json")
            if (mapping["hashes"] != m["hashes"] or summary["final_central_virial_pressure_Pa"] is not None
                    or summary["final_laplace_pressure_Pa"] is not None):
                raise ValueError(f"Invalid mapping or pressure proxy at {run}")
            gamma = mapping["native"]["gamma"]
        elif solver == "sphipc_cuda":
            audit = read_json(run/"audit.json")
            if not audit["passed"] or not audit["mass_budget_passed"]:
                raise ValueError(f"Native audit failed at {run}")
            gamma = None
        else:
            raise ValueError(f"Unrecognized solver at {run}")
        if (res, solver, gamma, arm) in seen:
            raise ValueError(f"Duplicate run at {run}")
        seen.add((res, solver, gamma, arm))
        fields = dict(resolution=res, solver=solver, arm=arm, peridyno_gamma=gamma)
        series = []
        for i, row in enumerate(csv_rows(run/"metrics.csv")):
            if int(row["outer"]):
                rho = tr.frame(i).rho
                if solver == "sphipc_cuda" and i == 0 and np.isnan(rho).all():
                    ratio = None  # Native trace starts recording density after the first step.
                elif np.isfinite(rho).all():
                    ratio = float(np.max(rho))/m["physics"]["rho0"]
                else:
                    raise ValueError(f"Incomplete density at frame {i} in {run}")
                series.append(dict(**fields, t_s=row["t_s"], sphericity=row["sphericity"],
                                   max_rho_over_rho0=ratio,
                                   peak_speed_m_s=row["max_speed_m_s"], mass_kg=row["active_mass_kg"]))
        if len(series) != len(tr.outer):
            raise ValueError(f"Incomplete metrics at {run}")
        rows.extend(series)
        records.append(dict(**fields, id=run.name, particles=tr.nf, outer_frames=len(series)-1,
                            peak_rho_over_rho0=max(s["max_rho_over_rho0"] for s in series[1:]),
                            final_sphericity=summary["final_sphericity"], wall_time_s=summary["wall_time_s"],
                            peak_ram_mib=summary["peak_ram_mib"], peak_vram_mib=summary["peak_vram_mib"],
                            source=version.get("commit", version.get("git_commit")),
                            adapter_sha256=version.get("adapter_sha256"),
                            profile=mapping["profile"] if mapping else None,
                            sha256={name:sha256(run/name) for name in ("metrics.csv", "summary.json", "audit.json")}))
    for res in batches:
        expected = {("sphipc_cuda", None, "standard"), ("sphipc_cuda", None, "no_surface_tension"),
                    ("peridyno_liu26", 0, "no_surface_tension"), ("peridyno_liu26", 6, "standard"),
                    ("peridyno_liu26", 2000, "standard")}
        if {(solver, gamma, arm) for level, solver, gamma, arm in seen if level == res} != expected:
            raise ValueError(f"Missing or unexpected arms at {res}")
    out.mkdir(parents=True, exist_ok=True)
    with (out/"curves.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for name in ("comparison_table.csv", "comparison_keyframes.png"):
        shutil.copyfile(base/"compare"/name, out/name)
        shutil.copyfile(standard/"compare"/name, out/("standard_" + name))
    plot(rows, out/"peridyno_sensitivity.png")
    save_json(out/"index.json", dict(batches={k:v.name for k,v in batches.items()}, inputs=hashes,
                                      binaries=binaries, runs=records, video_sha256=videos))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("standard", type=Path)
    parser.add_argument("extra", type=Path, nargs=2, help="The two gamma=2000 runs")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    collect(args.base, args.standard, args.extra, args.out)
