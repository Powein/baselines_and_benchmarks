"""Archive full-window CPS comparisons and independently certify interrupted prefixes."""
import argparse
import csv
from pathlib import Path
import shutil
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sphbench.adapters.native import Native
from sphbench.io import Paths, csv_rows, fingerprint, read_json, save_json, sha256
from sphbench.ir import stage_steps, validate, verify_controls
from sphbench.trajectory import Trajectory
from sphbench_cps import check_endpoints

BRIDGE = "g3_elastocapillary_clumping"
DAM = "g3_dam_baffle"
FIELDS = ["t_s", "outer", "tip_gap_m", "max_bend_m", "bridge_mass_kg", "ss_active_terms",
          "tip_dx_m", "elevated_baffle_mass_kg", "active_mass_kg", "min_collision_det_F", "max_speed_m_s"]


def summary(run, reader):
    m = validate(run/"case_bundle")
    meta, s = read_json(run/"run_meta.json"), read_json(run/"summary.json")
    stage, = m["stages"]
    job = run/"native_raw"/stage["name"]
    version = meta["solver_version"]
    if (meta["case_sha256"] != fingerprint(m) or meta["status"] != s["status"] or
            meta["solver"] != s["solver"] or m["case_id"] not in (BRIDGE, DAM)):
        raise ValueError(f"Unverified source {run}")
    rows = list(csv_rows(job/"steps.csv"))
    accepted = [row for row in rows if row["accepted"] == "1"]
    counts = [int(row["newton_count"]) for row in accepted]
    cost = read_json(run/"cost.json")
    if len(counts) != cost["accepted_segments"]:
        raise ValueError("Step count differs from the solver cost ledger")
    record = dict(id=run.name, case=m["case_id"], arm=m["arm_id"], resolution=m["resolution"],
                  status=s["status"], solver=s["solver"], backend=version["backend"], counts=m["counts"],
                  stage=stage, inputs=m["hashes"], case_sha256=meta["case_sha256"],
                  solver_commit=version["git_commit"], executable_sha256=version["executable_sha256"],
                  adapter_sha256=version.get("adapter_sha256"), benchmark=meta["benchmark_version"],
                  accepted_segments=len(counts), outer_frames=cost["outer_frames"],
                  newton_total=sum(counts), newton_median=statistics.median(counts), newton_max=max(counts),
                  wall_time_s=cost["wall_time_s"], peak_ram_mib=cost["peak_ram_mib"],
                  peak_vram_mib=cost.get("peak_vram_mib"), exit_code=cost.get("exit_code"),
                  accepted_x_sha256=sha256(job/"accepted_x.f64"))
    if s["solver"].startswith("cps_"):
        mapping = read_json(run/"native_raw/parameter_mapping.json")
        record.update(native=mapping["native"], mass_ratio=mapping["mass_over_rho0_d3_range"],
                      io_cpp_sha256=version["source_checkout"]["adapter_cpp_sha256"],
                      proxy_steps=sum(int(row["proxy_terms"]) > 0 for row in accepted),
                      moving_contact_steps=sum(int(row["sf_movable_terms"]) > 0 for row in accepted))
    if s["status"] == "partial":
        # Reopen the entire accepted stream, including substeps after the last outer frame.
        # A partial replay exits nonzero by design. Never count that as a full audit.
        if s["failure_phase"] != "solve" or rows[-1]["accepted"] != "0" or len(rows) != len(counts)+1:
            raise ValueError("Expected one failed attempt after a closed prefix")
        if sha256(reader.exe) != version["geometry_reader"]["executable_sha256"]:
            raise ValueError("Independent geometry reader changed")
        code, audit = reader._geometry_replay(job, job, "prefix_replay")
        checkpoint = job/"final_state"/f"state_{len(counts)}"
        end = float(accepted[-1]["time_end_s"])
        n = m["counts"]["nodes"]
        if (code != 1 or audit["accepted_segments"] != len(counts) or audit["end_s"] != end or
                audit["expected_frames"] != stage_steps(stage) or audit["completed_frames"] != cost["outer_frames"]
                or not end == s["final_time_s"] == read_json(checkpoint/"state.json")["time_s"]
                or not np.array_equal(np.fromfile(checkpoint/"x.bin", "<f8"),
                                      np.fromfile(job/"accepted_x.f64", "<f8", offset=(len(counts)-1)*24*n))):
            raise ValueError("Inconsistent prefix or recovery checkpoint")
        audit["prefix_geometry_passed"] = all(audit[name] == 0 for name in (
            "fluid_solid_hits", "solid_solid_hits", "tet_segment_failures", "linear_collision_tet_failures"))
        record.update(prefix_replay=audit, failed_attempt_1based=len(counts)+1,
                      error=(job/"solver.err").read_text().strip(), final_time_s=end,
                      restart={k: sha256(checkpoint/(k+".bin")) for k in ("x", "v")})
        return record, []
    audit = read_json(run/"audit.json")
    if (s["status"] != "completed" or not audit["passed"] or not audit["mass_budget_passed"] or
            not np.isclose(s["final_time_s"], stage["duration_s"], atol=1e-14, rtol=1e-12)):
        raise ValueError("Incomplete or unaudited comparison")
    tr = Trajectory(run/"standard_trajectory")
    if len(tr.t) != len(accepted)+1:
        raise ValueError("Unexpected trajectory size")
    if s["solver"].startswith("cps_"):
        check_endpoints(job, stage, m["counts"])
        speeds = (np.linalg.norm(tr.data["v"][i, :tr.nf], axis=1).max() for i in range(len(accepted)))
        record["max_start_cfl"] = max(float(row["actual_dt_s"])*v/tr.info["dx_m"]
                                       for v, row in zip(speeds, accepted, strict=True))
    record.update(audit=audit, summary=s, metrics_sha256=sha256(run/"metrics.csv"))
    data = [{k: row.get(k, "") for k in FIELDS} for row in csv_rows(run/"metrics.csv")]
    if len(data) != len(tr.t) or not np.array_equal(tr.t, [float(row["t_s"]) for row in data]):
        raise ValueError("Mismatched probe clock")
    return record, data


def plot(lines, out):
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 7), layout="constrained")
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#d6dfe6", lw=.65)
        ax.set_xlabel("Time (ms)")
    for ax, res in zip(axes[0], ("base", "standard")):
        ax.set_title(f"Clamped strips   /   {res}", loc="left", weight="bold")
        ax.set_ylabel("Tip gap (mm)")
    axes[1, 0].set_title("Base mesh   /   time-step sensitivity", loc="left", weight="bold")
    axes[1, 0].set_ylabel("Tip gap (mm)")
    axes[1, 1].set_title("Dam break   /   compliant baffle", loc="left", weight="bold")
    axes[1, 1].set_ylabel("Tip displacement (mm)")
    for r, data in lines:
        if not data:
            continue
        key, arm, level = r["solver"], r["arm"], r["resolution"]
        joint = key == "sphipc_cuda"
        color = "#0d6482" if joint else "#c15523"
        t = 1000*np.array([float(v["t_s"]) for v in data])
        field = "tip_gap_m" if r["case"] == BRIDGE else "tip_dx_m"
        y = 1000*np.array([float(v[field]) for v in data])
        if r["case"] == DAM:
            if joint or (key == "cps_xie23_psd" and r["backend"] == "cpu"):
                axes[1, 1].plot(t, y, lw=1.6, color=color, label="Joint" if joint else "CPS (PSD)")
            continue
        if key not in ("cps_xie23", "sphipc_cuda") or r["backend"] == "cpu":
            continue
        if arm != "half_dt":
            label = "CPS" if not joint else "Joint, zero tension"
            if arm == "hydrophilic":
                label, color = "Joint, 30°", "#25825d"
            axes[0, int(level=="standard")].plot(t, y, lw=1.8, color=color, label=label)
        if level == "base" and arm != "hydrophilic":
            label = ("Joint" if joint else "CPS") + f', {r["stage"]["dt_s"]*1000:g} ms'
            axes[1, 0].plot(t, y, "--" if arm == "half_dt" else "-", color=color, lw=1.6, label=label)
    top = max(ax.dataLim.ymax for ax in axes[0])
    for ax in axes[0]:
        ax.set_ylim(0., top*1.08)
    for ax in axes.flat:
        ax.margins(x=0)
        ax.legend(frameon=False, ncols=2, fontsize=8, loc="best")
    fig.savefig(out/"observations.png", dpi=165)
    plt.close(fig)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--comparisons", nargs="+", type=Path, required=True)
    cli.add_argument("--extra", nargs="+", type=Path, required=True)
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--video-root", type=Path, help="Local directory for the three-way bridge comparison")
    args = cli.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    runs, galleries = [], {}
    for batch in args.comparisons:
        gallery = batch/"compare"
        index = read_json(gallery/"comparison_manifest.json")
        spec = read_json(batch/"suite_manifest.json")["definition"]
        name = spec["suite_id"]+"_"+spec["resolution"]
        galleries[name] = dict(batch=batch.name, video_sha256=sha256(gallery/index["video"]))
        for entry in index["runs"]:
            run = (gallery/entry["path"]).resolve()
            frozen = validate(batch/"bundles"/entry["arm"])
            if fingerprint(frozen) != entry["case_sha256"] or validate(run/"case_bundle") != frozen:
                raise ValueError("Compared bundle differs from verified input")
            runs.append(run)
        for ext in ("keyframes.png", "curves.png", "table.csv"):
            shutil.copyfile(gallery/("comparison_"+ext), out/(name+"_"+ext))
    runs.extend(r.resolve() for r in args.extra)
    reader = Native(Paths(), "cpu")
    lines, groups = [], {}
    for run in runs:
        r, data = summary(run, reader)
        lines.append((r, data))
        controls = groups.setdefault((r["case"], r["resolution"]), {})
        bundle = run/"case_bundle"
        if r["arm"] in controls and validate(controls[r["arm"]]) != validate(bundle):
            raise ValueError("Solvers did not see identical IR")
        controls[r["arm"]] = bundle
    checks = {}
    for (case, level), bundles in groups.items():
        allowed = {"hydrophilic": ["physics.surface_tension"], "half_dt": ["stages.0.dt_s"]}
        base = "soft" if case == DAM else "no_surface_tension"
        checks[case+"_"+level] = verify_controls(bundles.values(), base, {k:allowed[k] for k in bundles if k != base},
                                                   ["solids_sha256", "initial_liquid_sha256"])
    if args.video_root:
        from sphbench.visuals import render
        # CPS has no wet arm. Keep this mechanism comparison separate from the
        # rectangular zero-tension solver suites checked by bench compare.
        for level in ("base", "standard"):
            selection = []
            for arm, solver in (("no_surface_tension", "cps_xie23"),
                                ("no_surface_tension", "sphipc_cuda"), ("hydrophilic", "sphipc_cuda")):
                run, = [path for path, (r, data) in zip(runs, lines, strict=True)
                        if data and r["case"] == BRIDGE and r["resolution"] == level
                        and r["arm"] == arm and r["solver"] == solver and r["backend"] != "cpu"]
                selection.append(run)
            folder = args.video_root/level
            contact = read_json(selection[-1]/"summary.json").get("first_ss_contact_s")
            render(selection, folder, comparison=True, fixed_bounds=True, detail_time_s=contact)
            name = "wet_bridge_"+level
            shutil.copyfile(folder/"comparison_keyframes.png", out/(name+".png"))
            if contact is not None:
                shutil.copyfile(folder/"comparison_detail.png", out/(name+"_contact.png"))
            galleries[name] = dict(ids=[r.name for r in selection],
                                   first_ss_contact_s=contact,
                                   video_sha256=sha256(folder/"comparison_side_by_side.mp4"))
    save_json(out/"index.json", dict(comparisons=galleries, controls=checks, runs=[r for r, _ in lines]))
    with (out/"curves.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=["id","case","resolution","arm","solver","backend",*FIELDS])
        writer.writeheader()
        for r, data in lines:
            for row in data:
                writer.writerow({k:r[k] for k in ("id","case","resolution","arm","solver","backend")} | row)
    plot(lines, out)


if __name__ == "__main__":
    main()
