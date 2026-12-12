"""Reduce a complete strip sweep, keeping contact and liquid connectivity separate."""
import argparse
import csv
from pathlib import Path

from matplotlib.figure import Figure
import numpy as np
from scipy.spatial import cKDTree

from sphbench.io import csv_rows, fingerprint, read_json, sha256
from sphbench.ir import load_arrays, validate, verify_controls
from sphbench.probes import components, load_probes
from sphbench.probes_group3 import _skin_faces
from sphbench.trajectory import Trajectory


def events(samples, solid_dhat):
    """Bracket the last bridge loss only if there is no subsequent reconnection."""
    time = np.array([float(r["t_s"]) for r in samples])
    gap = np.array([float(r["tip_gap_m"]) for r in samples])
    bridge = np.array([float(r["bridge_mass_kg"]) for r in samples])
    if (not np.isfinite([time, gap, bridge]).all() or time[0] != 0 or np.any(np.diff(time) <= 0)
            or bridge[0] <= 0 or min(bridge) < 0 or min(gap) < 0):
        raise ValueError("Invalid bridge or clock")
    # IPC counts may include self-contact. Check that the two independently
    # tracked inner edges also enter the barrier support at that endpoint.
    active = np.array([False, *(int(r["ss_active_terms"]) > 0 for r in samples[1:])])
    tips = active & (gap < solid_dhat)
    hits = time[tips]
    last = np.flatnonzero(bridge > 0)[-1]
    lost = last < len(time)-1
    return dict(min_gap_m=gap.min(), min_at_s=time[gap.argmin()], final_gap_m=gap[-1],
                ss_endpoints=int(active.sum()), tip_endpoints=len(hits),
                first_tip_s=hits[0] if len(hits) else None,
                first_tip_prev_s=time[np.argmax(tips)-1] if len(hits) else None,
                first_tip_bridge_kg=bridge[np.argmax(tips)] if len(hits) else None,
                final_tip_active=int(tips[-1]),
                bridge_losses=int(np.count_nonzero((bridge[:-1] > 0) & (bridge[1:] == 0))),
                last_bridge_s=time[last] if lost else None, separated_s=time[last+1] if lost else None,
                final_bridge_kg=bridge[-1], final_attached_kg=float(samples[-1]["attached_mass_kg"]))


def inventory(case, trajectory, sample):
    """Repeat final component ownership at three wall thresholds, keeping connectivity fixed."""
    probe, = load_probes(case, trajectory, None)
    f = trajectory.frame(-1)
    x, mass = probe.fluid(f)
    count, labels = components(x, probe.dx)
    tree = cKDTree(x)
    faces = [f.x[probe.faces(name)] for name in probe.options["bodies"]]

    def split(reach):
        owner = np.zeros(count, dtype=int)
        for i, triangles in enumerate(faces):
            hits = _skin_faces(x, tree, triangles, reach*probe.dx) >= 0
            owner[np.unique(labels[hits])] += 1 << i
        return np.bincount(owner[labels], weights=mass, minlength=4)

    free, left, right, bridge = split(.95)
    if not np.allclose([bridge, left+right+bridge],
                       [float(sample[k]) for k in ("bridge_mass_kg", "attached_mass_kg")], rtol=1e-12, atol=1e-18):
        raise ValueError("Final ownership differs from the trajectory probe")
    return dict(free_kg=free, left_only_kg=left, right_only_kg=right,
                bridge_085dx_kg=split(.85)[3], bridge_105dx_kg=split(1.05)[3])


def collect(root):
    batch = read_json(root/"batch.json")
    checks = read_json(root/"controls.json")
    if batch["errors"] or set(batch["runs"]) != set(checks["varied_fields"]):
        raise ValueError("Incomplete batch")
    folders = [root/p for p in batch["runs"].values()]
    invariants = {arm: ["initial_liquid_sha256"] for arm in batch["runs"]}
    replay = verify_controls([root/"source", *(p/"case_bundle" for p in folders)],
                             checks["baseline_arm"], checks["varied_fields"], invariants)
    for key in ("differences", "fingerprints"):
        if replay[key] != checks[key]:
            raise ValueError("Run inputs differ from the verified design")
    records = []
    for arm, p in zip(batch["runs"], folders, strict=True):
        meta, s = read_json(p/"run_meta.json"), read_json(p/"summary.json")
        m = validate(p/"case_bundle")
        if m["arm_id"] != arm or fingerprint(m) != meta["case_sha256"]:
            raise ValueError(f"Input mismatch in {arm}")
        young = np.unique(load_arrays(p/"case_bundle", m)["tet_young"]).item()
        stage, = m["stages"]
        initial, = csv_rows(p/"native_raw"/stage["name"]/"initial_contact.csv")
        audit = read_json(p/"audit.json")
        segment, = audit["stages"]
        samples = list(csv_rows(p/"metrics.csv"))
        if (s["status"] != "completed" or not audit["passed"] or not s["mass_budget_passed"]
                or int(initial["active"]) or float(initial["peak_free_force_N"]) != 0.
                or segment["accepted_segments"] != len(samples)-1
                or abs(float(samples[-1]["t_s"])-stage["duration_s"]) > 1e-12
                or any(segment[k] for k in ("fluid_solid_hits", "solid_solid_hits", "tet_segment_failures"))):
            raise ValueError(f"Incomplete or unaudited trajectory in {arm}")
        phys = m["physics"]
        records.append(dict(young_Pa=young, angle_deg=phys["equilibrium_angles"][0],
                            area="reference" if phys["wetting_reference_area"] else "current",
                            dt_s=stage["dt_s"], duration_s=stage["duration_s"],
                            **events(samples, float(initial["solid_dhat_m"])),
                            **inventory(m, Trajectory(p/"standard_trajectory"), samples[-1]),
                            solid_dhat_m=initial["solid_dhat_m"], half_gap_pressure_Pa=initial["half_gap_pressure_Pa"],
                            segments=segment["accepted_segments"], rejections=s["bisection_rejections"],
                            min_det=segment["min_segment_det_F"],
                            fluid_solid_hits=segment["fluid_solid_hits"], solid_solid_hits=segment["solid_solid_hits"],
                            inversions=segment["tet_segment_failures"], mass_error_kg=segment["mass_balance_error_kg"],
                            initial_mass_kg=segment["initial_kg"],
                            arm=arm, batch=root.name, run=p.name, case_sha256=meta["case_sha256"],
                            solver_sha256=meta["solver_version"]["executable_sha256"],
                            time_sha256=sha256(p/"standard_trajectory"/"t_s.npy"),
                            x_sha256=sha256(p/"standard_trajectory"/"x.npy")))
    for r in records:
        if r["angle_deg"] == 90 and r["area"] == "reference":
            paired, = (v for v in records if v["area"] == "current" and all(
                v[k] == r[k] for k in ("angle_deg", "dt_s", "young_Pa")))
            if any(paired[k] != r[k] for k in ("time_sha256", "x_sha256")):
                raise ValueError("Nonzero area effect at a neutral coating")
    return records


def combine(roots):
    if len({fingerprint(validate(root/"source")) for root in roots}) != 1:
        raise ValueError("Combine only batches with the same source case and observation window")
    rows = [row for root in roots for row in collect(root)]
    if len({r["solver_sha256"] for r in rows}) != 1:
        raise ValueError("Mixed solver binaries")
    if len({r["arm"] for r in rows}) != len(rows):
        raise ValueError("Repeated arm")
    return sorted(rows, key=lambda r: (r["young_Pa"], r["angle_deg"], -r["dt_s"], r["area"]))


def plot_scan(rows, path):
    """Categorical axes represent sampled conditions only. No interpolated phase boundary."""
    dt, = {r["dt_s"] for r in rows}
    duration, = {r["duration_s"] for r in rows}
    lookup = {(r["young_Pa"], r["angle_deg"]): r for r in rows if r["area"] == "current"}
    moduli = sorted({k[0] for k in lookup})
    angles = sorted({k[1] for k in lookup})
    if len(lookup) != len(moduli)*len(angles):
        raise ValueError("Rectangular current-area grid required")
    fig = Figure(figsize=(max(7, .96*len(angles)), 2.5+1.05*len(moduli)), layout="constrained")
    axes = fig.subplots(2)
    for ax, label, field, cmap in zip(axes,
            ["First tip contact (ms)", f"Liquid bridging both strips at {duration*1e3:g} ms (%)"],
            ["time", "mass"], ["Blues", "BuGn"], strict=True):
        data = np.zeros((len(moduli), len(angles)))
        for (i, j) in np.ndindex(data.shape):
            row = lookup[moduli[i], angles[j]]
            if field == "time":
                data[i, j] = (row["first_tip_s"] or np.nan)*1e3
            else:
                data[i, j] = 100*row["final_bridge_kg"]/row["initial_mass_kg"]
        ax.set_facecolor("#eff1f3")
        image = ax.imshow(data, cmap=cmap, aspect="auto", interpolation="nearest", vmin=0,
                          vmax=100 if field == "mass" else None)
        for (i, j), value in np.ndenumerate(data):
            text = "—" if np.isnan(value) else f"{value:.1f}"
            ax.text(j, i, text, ha="center", va="center", fontsize=11,
                    color="white" if image.norm(value) > .61 else "#132a42")
        ax.set_xticks(range(len(angles)), [f"{a:g}°" for a in angles])
        ax.set_yticks(range(len(moduli)), [f"{e/1000:g}" for e in moduli])
        ax.set_ylabel("Young’s modulus (kPa)")
        ax.set_title(label, loc="left", fontweight="bold", pad=10)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
    axes[0].set_title("—  no activation observed", loc="right", color="#526376", fontsize=10)
    axes[1].set_xlabel(f"Equilibrium angle   ·   current area   ·   outer step {dt*1e3:g} ms", labelpad=10)
    fig.savefig(path, dpi=180)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("roots", type=Path, nargs="+")
    cli.add_argument("--out", type=Path, help="CSV destination, defaults to the batch folder")
    cli.add_argument("--plot", action="store_true", help="Plot one rectangular, single-step grid beside the CSV")
    args = cli.parse_args()
    rows = combine(args.roots)
    target = args.out or args.roots[0]/"strips.csv"
    target.parent.mkdir(parents=True, exist_ok=True)
    if args.plot:
        plot_scan(rows, target.with_suffix(".png"))
    with target.open("w", encoding="utf-8", newline="") as f:
        table = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        table.writeheader()
        table.writerows(rows)
    print(f"{len(rows)} runs, {sum(r['segments'] for r in rows)} audited segments")


if __name__ == "__main__":
    main()
