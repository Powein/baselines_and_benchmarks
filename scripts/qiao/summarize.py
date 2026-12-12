"""Check that material, geometry, clocks and source identities match before reducing plate data."""
import argparse
import csv
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import wasserstein_distance

from sphbench.adapters.native import Native
from sphbench.io import Paths, csv_rows, fingerprint, read_json, save_json, sha256
from sphbench.ir import validate, verify_controls
from sphbench.trajectory import Trajectory


MAIN = ("angle_60","angle_90","angle_120")
SOLVERS = ("sphipc_cuda","qiao26")
LEVELS = ("base","standard")
LABELS = ("Joint","Qiao et al.")
COLORS = ("#00698b","#b54d24")
PROBES = ("t_s", "drop_height_m", "spread_radius_m", "apparent_angle_deg", "y_min_over_dx",
          "max_speed_m_s", "mean_active_density_kg_m3", "active_mass_kg", "kinetic_energy_J")


def meridian(case, s, samples=2049):
    """Recover the BA profile from the stock contact radius and global vertical force balance."""
    p = case["physics"]
    angle = np.deg2rad(p["equilibrium_angles"][0])
    height, foot = s["final_ba_height_m"], s["final_ba_footprint_m"]
    volume = s["initial_kg"]/p["rho0"]
    inv_l2 = abs(p["gravity"])*p["rho0"]/p["surface_tension"]
    apex = 2/(2*np.sin(angle)/foot+inv_l2*(volume/(np.pi*foot**2)-height))
    def derivative(phi, u):
        r, z, _ = u
        curvature = 2+inv_l2*apex**2*z-np.sin(phi)/r
        return np.array([np.cos(phi),np.sin(phi),np.pi*r*r*np.sin(phi)])/curvature
    eps = 1e-5
    sol = solve_ivp(derivative, (eps, angle), [eps,eps**2/2,np.pi*eps**4/4],
                    t_eval=np.linspace(eps, angle, samples), rtol=1e-10, atol=1e-12)
    r, z, v = sol.y*np.array([[apex],[apex],[apex**3]])
    if not sol.success or not np.allclose([r[-1],z[-1],v[-1]], [foot,height,volume], rtol=1e-6, atol=0):
        raise ValueError("Axisymmetric reference does not recover height, contact radius and volume")
    return r, height-z, v


def vertical_distance(tr, case, s, samples):
    _, y, v = meridian(case, s, samples)
    return float(wasserstein_distance(tr.data["x"][-1,:tr.nf,1], (y[1:]+y[:-1])/2,
                                      tr.data["mass"][:tr.nf], np.diff(v)))


def terminal_probe(tr, dx):
    xyz = tr.data["x"][-1, :tr.nf]
    com = np.average(xyz, axis=0, weights=tr.data["mass"][:tr.nf])
    h = xyz[:, 1].max()+.5*dx
    # The registered case has y=0. Match the stock footprint detector exactly at 0.95d.
    def footprint(ratio):
        pts = xyz[xyz[:, 1] <= ratio*dx]
        if not len(pts):
            return None
        radius = np.linalg.norm((pts-com)[:, [0,2]], axis=1).max()+.5*dx
        return dict(count=len(pts), radius_m=float(radius), angle_deg=float(np.rad2deg(2*np.arctan2(h, radius))))
    return {str(k):footprint(k) for k in (.75,.95,1.15)}


def prefix(run, m, record, reader):
    stage = m["stages"][0]
    job = run/"native_raw"/stage["name"]
    rows = list(csv_rows(job/"steps.csv"))
    code, audit = reader._geometry_replay(job, job, "prefix_replay")
    if (code != 1 or audit["accepted_segments"] != record["segments"] or
            audit["completed_frames"] != record["frames"] or
            audit["end_s"] != record["end_s"] or audit["end_s"] >= stage["duration_s"] or
            sum(row["accepted"] == "1" for row in rows) != record["segments"]):
        raise ValueError(f"Prefix audit or clock mismatch in {run}")
    audit["prefix_geometry_passed"] = audit["fluid_solid_hits"] == 0
    record.update(prefix_replay=audit, last_accepted_sha256=sha256(job/"accepted_x.f64"),
                  failure=(job/"solver.err").read_text(encoding="utf8",errors="replace").strip())
    return record, []


def collect(run, reader):
    case = validate(run/"case_bundle")
    meta = read_json(run/"run_meta.json")
    s, cost = read_json(run/"summary.json"), read_json(run/"cost.json")
    stage, = case["stages"]
    version = meta["solver_version"]
    if (meta["case_sha256"] != fingerprint(case) or s["status"] != meta["status"] or
            s["solver"] != meta["solver"] or meta["solver"] not in SOLVERS or
            s["arm"] != case["arm_id"] or s["resolution"] != case["resolution"]):
        raise ValueError(f"Case or metadata mismatch in {run}")
    record = dict(id=run.name, solver=s["solver"], arm=s["arm"], level=s["resolution"],
                  status=s["status"], case_sha256=meta["case_sha256"], counts=case["counts"],
                  inputs=case["hashes"], stage=stage, end_s=s["final_time_s"], benchmark=meta["benchmark_version"],
                  commit=version.get("git_commit"), executable_sha256=version["executable_sha256"],
                  adapter_sha256=version.get("adapter_sha256"), device=version.get("device"),
                  frames=cost["outer_frames"], segments=cost["accepted_segments"], wall_s=cost["wall_time_s"],
                  peak_ram_mib=cost.get("peak_ram_mib"), peak_vram_mib=cost.get("peak_vram_mib"))
    if s["solver"] == "qiao26":
        record["mapping"] = read_json(run/"native_raw/parameter_mapping.json")["native"]
        record["reader_sha256"] = version["geometry_reader"]["executable_sha256"]
        if sha256(reader.exe) != record["reader_sha256"]:
            raise ValueError("Independent geometry reader changed")
    if meta["status"] == "partial" and meta["failure_phase"] == "solve":
        return prefix(run, case, record, reader)
    audit, tr = read_json(run/"audit.json"), Trajectory(run/"standard_trajectory")
    if (not audit["passed"] or not audit["mass_budget_passed"] or s["status"] != "completed" or
            audit["fluid_solid_ccd_hits"] != 0 or not np.isclose(tr.t[-1], stage["duration_s"], rtol=0., atol=1e-13)
            or len(tr.t) != record["segments"]+1 or len(tr.outer) != record["frames"]+1):
        raise ValueError(f"Not a complete audited trajectory: {run}")
    table = [row for row in csv_rows(run/"metrics.csv") if row["outer"]=="1"]
    times = np.array([float(row["t_s"]) for row in table])
    if not np.array_equal(times, tr.t[tr.outer]):
        raise ValueError("Probe and trajectory clocks disagree")
    dx = case["physics"]["diameter"]
    threshold = terminal_probe(tr, dx)
    theta = threshold["0.95"]
    if (theta is None) != (s["final_apparent_angle_deg"] is None) or (theta is not None and
            not np.isclose(theta["angle_deg"], s["final_apparent_angle_deg"], rtol=0, atol=1e-10)):
        raise ValueError("Stock footprint was not reproduced")
    # Last 8 ms, left-open for an equal physical integration window at either resolution.
    window = [row for row in table if float(row["t_s"])>.032+1e-13]
    angles = [float(row["apparent_angle_deg"]) for row in window if row["apparent_angle_deg"]]
    record.update(summary=s, audit=audit, metrics_sha256=sha256(run/"metrics.csv"), threshold=threshold,
                  tail_samples=len(window), valid_tail_angles=len(angles),
                  tail_median_deg=float(np.median(angles)) if angles else None,
                  tail_height_mm=float(np.mean([1000*float(row["drop_height_m"]) for row in window])),
                  min_y_dx=float(min(float(row["y_min_over_dx"]) for row in table)))
    if s["solver"] == "qiao26":
        record["max_mach"] = s["max_speed_m_s"]/record["mapping"]["c_m_s"]
    if case["physics"]["surface_tension"] > 0:
        record["vertical_W1_m"] = vertical_distance(tr, case, s, 2049)
        record["quadrature_change_m"] = abs(record["vertical_W1_m"]-vertical_distance(tr, case, s, 1025))
    rows = [dict(id=run.name, solver=s["solver"], arm=s["arm"], level=s["resolution"],
                 **{k:r[k] for k in PROBES}) for r in table]
    return record, rows


def plot(out, records):
    fig, axes = plt.subplots(2, 3, figsize=(12,6.1), layout="constrained", sharex=True)
    for i, level in enumerate(LEVELS):
        for j, arm in enumerate(MAIN):
            ax = axes[i,j]
            for solver, label, color in zip(SOLVERS,LABELS,COLORS,strict=True):
                _, rec, points = records[level,arm,solver]
                t = 1e3*np.array([float(p["t_s"]) for p in points])
                ax.plot(t, [float(p["apparent_angle_deg"] or "nan") for p in points],
                        lw=1.5, label=label, color=color)
            ax.axhline(rec["summary"]["final_ba_apparent_angle_deg"], color="#4b5259", ls="--", lw=1.2,
                       label="Bashforth–Adams")
            ax.set(xlim=(0,40),ylim=(25,180),yticks=[30,60,90,120,150,180])
            ax.spines[["top","right"]].set_visible(False)
            ax.grid(axis="y", lw=.6, alpha=.4)
            if i == 0:
                ax.set_title(f'Young angle {arm[6:]}°',loc="left",weight="bold")
            else:
                ax.set_xlabel("Time (ms)")
            if not j:
                ax.set_ylabel(f'{level}    /    Apparent angle (°)')
    axes[0,0].legend(frameon=False, fontsize=9, loc="upper right")
    fig.savefig(out/"angles.png", dpi=160)
    plt.close(fig)

    # Real, unmirrored raw particles at the same time. No inferred surface.
    fig, axes = plt.subplots(2,3, figsize=(11.5,4.9), layout="constrained", sharex=True, sharey=True)
    for i, solver in enumerate(SOLVERS):
        for j, arm in enumerate(MAIN):
            run, rec, points = records["standard",arm,solver]
            tr = Trajectory(run/"standard_trajectory")
            dx = 1000*tr.info["dx_m"]
            pts = tr.data["x"][-1,:tr.nf]*1000
            pts = pts[abs(pts[:,2])<=.65*dx]
            ax = axes[i,j]
            ax.set(xlim=(-3.1,3.1),ylim=(-.1,2.9),aspect="equal")
            ax.scatter(pts[:,0], pts[:,1], s=16, linewidth=0, color=COLORS[i], alpha=.82)
            r, y, _ = meridian(read_json(run/"case_bundle/case.json"),rec["summary"])
            ax.plot(1000*np.r_[-r[::-1],r],1000*np.r_[y[::-1],y], color="#30343a",lw=1.1,ls="--")
            ax.axhline(0,color="#343e46",lw=1.4)
            ax.axhline(.95*dx,color="#888888",lw=.8,ls=":")
            ax.spines[["top","right","bottom"]].set_visible(False)
            if i == 0:
                ax.set_title(f'Young angle {arm[6:]}°',loc="left",weight="bold")
            else:
                ax.set_xlabel("x (mm)")
            if not j:
                ax.set_ylabel(LABELS[i]+"    /    y (mm)")
    fig.suptitle("40 ms    /    |z| ≤ 0.65d    /    dashed Bashforth–Adams profile    /    dotted line at 0.95d", fontsize=12)
    fig.savefig(out/"sections.png",dpi=175)
    plt.close(fig)

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--gallery", type=Path, nargs=2, required=True)
    cli.add_argument("--roots", type=Path, nargs="+", required=True, help="Roots above g1_sessile_drop")
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    reader = Native(Paths(), "cpu")
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    records, groups, videos = {}, {}, {}
    for root in args.roots:
        for path in sorted(root.glob("g1_sessile_drop/*/*/*/*/summary.json")):
            run = path.parent.resolve()
            r, rows = collect(run, reader)
            level, arm, solver = r["level"], r["arm"], r["solver"]
            key = level, arm, solver
            if key in records:
                raise ValueError(f"Duplicate input {key}")
            records[key] = run, r, rows
            bundle = run/"case_bundle"
            arms = groups.setdefault(level,{})
            if arm in arms and validate(arms[arm]) != validate(bundle):
                raise ValueError(f"Different input in pair {key}")
            arms[arm] = bundle
    for batch in args.gallery:
        manifest = read_json(batch/"suite_manifest.json")
        spec = manifest["definition"]
        level = spec["resolution"]
        gallery = batch/"compare"
        info = read_json(gallery/"comparison_manifest.json")
        if manifest["status"] != "verified" or not all(manifest["preflight"].values()):
            raise ValueError("Missing independent native preflight")
        if {(x["arm"], x["solver"]) for x in info["runs"]} != {(a,s) for a in MAIN for s in SOLVERS}:
            raise ValueError("Unexpected comparison panels")
        for x in info["runs"]:
            run, row, _ = records[level,x["arm"],x["solver"]]
            if (run != (gallery/x["path"]).resolve() or row["case_sha256"] != x["case_sha256"] or
                    validate(run/"case_bundle") != validate(batch/"bundles"/x["arm"])):
                raise ValueError("Gallery and source do not agree")
        videos[level] = dict(id=batch.name, sha256=sha256(gallery/info["video"]))
        for name in ["comparison_keyframes.png","comparison_table.csv"]:
            shutil.copyfile(gallery/name, out/(level+"_"+name))
    controls = {}
    for level, arms in groups.items():
        allowed = {}
        for a in arms:
            if a == "angle_60":
                continue
            diff = [] if a == "angle_60_half" else ["physics.surface_tension" if a == "no_surface_tension"
                                                  else "physics.equilibrium_angles.0"]
            if a.endswith("_half"):
                diff.append("external_baselines.qiao.qiao26.dt_divisor")
            allowed[a] = diff
        controls[level] = verify_controls(arms.values(),"angle_60",allowed,["solids_sha256","initial_liquid_sha256"])
    all_rows = [row for _, _, rows in records.values() for row in rows]
    with (out/"curves.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=all_rows[0].keys())
        writer.writeheader()
        writer.writerows(all_rows)
    save_json(out/"index.json", dict(controls=controls, galleries=videos, runs=[r for _,r,_ in records.values()]))
    plot(out, records)


if __name__ == "__main__":
    main()
