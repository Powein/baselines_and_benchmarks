"""Compare existing soft-ball runs on a verified common P1 mesh and outer clock."""
import argparse
import csv
from pathlib import Path
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sphbench.io import fingerprint, Paths, read_json, save_json
from sphbench.ir import build, load_arrays, stage_steps, validate
from sphbench.trajectory import Trajectory
from sphbench.visuals import render


def sticky_settings(case, driver):
    """Separate normal-adhesion range from barrier support and check the archived override."""
    opts = case["external_baselines"]["ipctk"]["sticky_ipc"]
    p = case["physics"]
    defaults = dict(newton_tol=p["newton_tol"], adhesion_set="improved", between_bodies=False)
    if ("half_gap_pressure_Pa" not in driver or "kappa" in driver
            or any(driver.get(k) != v for k, v in opts.items())
            or any(driver.get(k, v) != opts.get(k, v) for k, v in defaults.items())
            or not 0 < driver["dhat_p"] or driver["dhat_a"] != 2*driver["dhat_p"]
            or driver["dhat"] != p["dhat"] or not 0 < driver["newton_tol"]
            or driver["eps_c"] < 0 or driver.get("adhesion_set", "improved") not in ("ipc", "improved")):
        raise ValueError("Unmatched pressure calibration, solver settings or adhesion law")
    return dict(eps_c=driver["eps_c"], dhat_a_m=driver["dhat_a"],
                **{k: driver.get(k, v) for k, v in defaults.items()})


def measure_run(run, paths, *, references=None):
    """Validate the entire source before selecting a common observation window."""
    case = validate(run/"case_bundle")
    meta = read_json(run/"run_meta.json")
    summary = read_json(run/"summary.json")
    audit = read_json(run/"audit.json")
    if (case["case_id"] != "g3_wet_soft_balls_collision" or meta["case_sha256"] != fingerprint(case)
            or meta["status"] != "completed" or summary["status"] != "completed"
            or audit.get("passed") is not True or audit.get("solid_solid_ccd_hits") != 0
            or audit.get("tet_inversion_failures") != 0):
        raise ValueError(f"Expected a completed and independently audited ball run: {run}")
    solver, arm = meta["solver"], case["arm_id"]
    if solver == "sticky_ipc":
        reference = "dry"
        driver = read_json(run/"native_raw/driver.json")
        settings = sticky_settings(case, driver)
        label = f"Sticky IPC · εc = {settings['eps_c']:g}"
    elif solver in ("sphipc_cpu", "sphipc_cuda"):
        reference = arm
        label = "Joint · "+arm.replace("_", " ")
    else:
        raise ValueError(f"Unknown solver {solver}")
    tr = Trajectory(run/"standard_trajectory")
    if (tr.info["groups"] != case["groups"] or tr.nf != case["counts"]["liquid_slots"]
            or summary.get("accepted_segments") != len(tr.t)-1
            or summary.get("outer_frames") != len(tr.outer)-1
            or audit.get("accepted_segments", len(tr.t)-1) != len(tr.t)-1):
        raise ValueError(f"Trajectory and run record differ: {run}")
    if tr.nf and (audit.get("fluid_solid_ccd_hits") != 0 or audit.get("mass_budget_passed") is not True):
        raise ValueError(f"Missing wet geometry or mass audit: {run}")
    stage, = case["stages"]
    times = np.arange(stage_steps(stage)+1)*stage["dt_s"]
    if (len(tr.outer) != len(times) or tr.outer[-1] != len(tr.t)-1
            or not np.allclose(tr.t[tr.outer], times, atol=1e-14, rtol=1e-12)):
        raise ValueError(f"Outer frames do not cover the declared clock: {run}")
    # Archived 18 ms runs predate the 60 ms window. Rebuild the current case at
    # the same physical prefix and compare all dynamics and geometry fields.
    if references is None:
        references = {}
    source = (reference, case["resolution"], stage["duration_s"])
    if source not in references:
        with tempfile.TemporaryDirectory() as temp:
            references[source] = validate(build(paths, case["case_id"], reference, case["resolution"],
                                                Path(temp)/"current", stage["duration_s"]))
    current = references[source]
    for key in ("physics", "stages", "hashes", "input", "groups", "emitters", "outflows"):
        if case[key] != current[key]:
            raise ValueError(f"Different {key} in {run}")
    a = load_arrays(run/"case_bundle", case)
    if solver == "sticky_ipc":
        shear = np.min(a["tet_young"]/(2*(1+a["tet_poisson"])))
        if (not np.isclose(driver["half_gap_pressure_Pa"], shear, rtol=1e-10)
                or driver["Y"] != a["tet_young"].min() or driver["dt_s"] != stage["dt_s"]
                or driver["steps"] != len(times)-1
                or not np.isclose(driver["barrier_stiffness_Pa"]*(2.25+1.5*np.log(4)), shear, rtol=1e-10)):
            raise ValueError(f"Unmatched material pressure, activation distance or clock in {run}")
    for name, values in (("x_initial", tr.frame(0).x), ("v_initial", tr.frame(0).v),
                         ("tets", tr.data["tet"]), ("surface", tr.data["tri"]),
                         ("mass", tr.data["mass"]), ("fixed", tr.data["fixed"]),
                         ("x_ref", tr.data["x_ref"]), ("body_id", tr.data["body_id"])):
        if not np.array_equal(values, a[name]):
            raise ValueError(f"Different trajectory {name} in {run}")
    centers, velocity, width, tips = [], [], [], []
    for body in ("left", "right"):
        group = next(g for g in case["groups"] if g["name"] == body)
        ids = slice(group["start"], group["start"]+group["count"])
        weights = a["mass"][ids]
        full = tr.data["x"][:, ids, 0]
        tips.append((np.max if body == "left" else np.min)(full, axis=1))
        x = full[tr.outer]
        centers.append(np.average(x, axis=1, weights=weights))
        velocity.append(np.average(tr.data["v"][tr.outer, ids, 0], axis=1, weights=weights))
        width.append(np.ptp(x, axis=1)/np.ptp(a["x_ref"][ids, 0]))
    values = np.column_stack((times, centers[1]-centers[0], velocity[1]-velocity[0],
                              np.maximum(0., 1.-np.mean(width, axis=0))))
    gap = tips[1]-tips[0]
    if not np.isfinite(values).all() or not np.isfinite(gap).all():
        raise ValueError(f"Nonfinite common measurements in {run}")
    version = meta["solver_version"]
    info = dict(label=label, solver=solver, arm=arm, run_id=run.name, resolution=case["resolution"],
                hashes=case["hashes"], case_sha256=meta["case_sha256"],
                executable_sha256=version["executable_sha256"], worker_sha256=version.get("worker_sha256"),
                accepted_segments=len(tr.t)-1, outer_steps=len(times)-1,
                bisection_rejections=summary.get("bisection_rejections"),
                source_free_restitution=summary.get("final_free_restitution"),
                min_segment_det_F=audit["min_segment_det_F"], solid_solid_ccd_hits=audit["solid_solid_ccd_hits"],
                tet_inversion_failures=audit["tet_inversion_failures"],
                fluid_solid_ccd_hits=audit.get("fluid_solid_ccd_hits") if tr.nf else None)
    if solver == "sticky_ipc":
        info.update(settings)
    return info, values, tr, gap


def read_run(run, paths):
    return measure_run(run, paths)[:2]


def check_common(rows):
    if len({info["label"] for info, _ in rows}) != len(rows) or len(rows) < 2:
        raise ValueError("Provide distinct comparison arms")
    versions = {}
    settings = {(info["dhat_a_m"], info.get("newton_tol"), info.get("adhesion_set"), info.get("between_bodies"))
                for info, _ in rows if info["solver"] == "sticky_ipc"}
    if len(settings) > 1:
        raise ValueError("This comparison varies strength only. Use calibrate.py for range sweeps")
    for info, _ in rows:
        pair = (info["executable_sha256"], info["worker_sha256"])
        if versions.setdefault(info["solver"], pair) != pair:
            raise ValueError("Solver binary or worker changed during comparison")
    wet = {info["hashes"]["initial_liquid_sha256"] for info, _ in rows
           if info["fluid_solid_ccd_hits"] is not None}
    if len(wet) > 1:
        raise ValueError("A common initial liquid fingerprint is required")
    if (len({info["hashes"]["solids_sha256"] for info, _ in rows}) != 1
            or not all(np.array_equal(values[:, 0], rows[0][1][:, 0]) for _, values in rows)):
        raise ValueError("A common solid fingerprint and physical clock are required")


def compare(runs, out, *, video=False):
    paths = Paths()
    rows = [read_run(r, paths) for r in runs]
    check_common(rows)
    # Multiple sweep batches are archived in launch order, independent of strength.
    if all(info["solver"] == "sticky_ipc" for info, _ in rows):
        paired = sorted(zip(runs, rows), key=lambda pair: pair[1][0]["eps_c"])
        runs, rows = map(list, zip(*paired))
    out.mkdir(parents=True, exist_ok=True)
    save_json(out/"runs.json", [info for info, _ in rows])
    with (out/"curves.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["solver", "arm", "t_s", "center_distance_m", "relative_velocity_m_s", "axial_compression"])
        for info, values in rows:
            writer.writerows([info["solver"], info["arm"], *v] for v in values)
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.5))
    fig.subplots_adjust(left=.07, right=.98, bottom=.16, top=.78 if len(rows) <= 5 else .72, wspace=.29)
    for i, (info, values) in enumerate(rows):
        for ax, data, title in zip(axes, (values[:, 1]*1e3, values[:, 2], values[:, 3]*100),
                ("Center distance (mm)", "Relative axial speed (m/s)", "Axial compression (%)")):
            ax.plot(1e3*values[:, 0], data, label=info["label"], color=f"C{i%10}",
                    ls="--" if info["solver"] == "sticky_ipc" else "-", lw=1.7)
            ax.set_title(title, fontsize=11)
            ax.grid(alpha=.2)
            ax.set_xlabel("Time (ms)")
            ax.margins(x=.01)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center",
               ncol=4 if len(rows) > 5 else len(rows), frameon=False)
    fig.savefig(out/"curves.png", dpi=150)
    plt.close(fig)
    if video:
        render(runs, out, comparison=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--video", action="store_true")
    args = parser.parse_args()
    compare(args.runs, args.out, video=args.video)
