"""Follow the rain-end pore particles into the lower chamber and the collection well."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sphbench.io import read_json, save_json
from sphbench.probes import Probe
from sphbench.probes_group4 import sponge_squeeze
from sphbench.visuals import Panels


def trace(run):
    panel = Panels(run, 1.)
    tr = panel.tr
    case = read_json(run/"case_bundle/case.json")
    opt = case["probes"]["sponge_squeeze"]
    end_rain = case["stages"][0]["duration_s"]
    sample = int(np.abs(tr.t - end_rain).argmin())
    if abs(tr.t[sample] - end_rain) > 1e-12:
        raise ValueError("Missing rain-end configuration")
    probe = Probe(sponge_squeeze, opt, case, tr, run)
    probe.sample(sample, tr.frame(sample))
    tagged = probe.state["rain_pore"]
    mass = tr.data["mass"][:tr.nf]
    plane = .5*(opt["rack_bottom_y_m"] + opt["well_lip_y_m"])
    first = np.full(tr.nf, np.nan)
    in_well = np.full(tr.nf, np.nan)
    tray = next(g for g in case["groups"] if g["name"] == "tray")
    tray_nodes = tr.data["x_ref"][tray["start"]:tray["start"]+tray["count"]]
    chamber = np.abs(tray_nodes[:,(0,2)]).max(axis=0)
    x0 = tr.data["x"][0,:tr.nf]
    for i,t in enumerate(tr.t):
        x = tr.data["x"][i,:tr.nf]
        if t < end_rain - 1e-12:
            x0 = x
            continue
        ids = np.flatnonzero(np.isnan(first) & (x0[:,1] > plane) & (x[:,1] <= plane))
        if len(ids):
            alpha = (x0[ids,1]-plane)/(x0[ids,1]-x[ids,1])
            crossing = x0[ids] + alpha[:,None]*(x[ids]-x0[ids])
            when = tr.t[i-1] + alpha*(t-tr.t[i-1])
            inside = (np.abs(crossing[:,(0,2)]) <= chamber).all(axis=1) & (when >= end_rain-1e-12)
            first[ids[inside]] = when[inside]
        well = (np.abs(x[:,(0,2)]) <= opt["well_half_xz_m"]).all(axis=1)
        in_well[well & (x[:,1] >= opt.get("well_floor_y_m", 0.)) & (x[:,1] <= opt["well_lip_y_m"]) & np.isnan(in_well)] = t
        x0 = x
    with (run/"rain_pore_tracers.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow(["particle_id","mass_kg","in_pore_at_rain_end","first_mid_chamber_after_rain_s",
                         "first_well_endpoint_after_rain_s"])
        for j in range(tr.nf):
            writer.writerow([j,mass[j],int(tagged[j]),first[j] if np.isfinite(first[j]) else None,
                             in_well[j] if np.isfinite(in_well[j]) else None])
    return panel, tagged, first, in_well, plane, chamber


def rail_end_views(panels, out):
    """Look along X so the finite rail ends and the open front are visible."""
    times = [t for t in (.100, .164, .216) if all(np.min(np.abs(panel.tr.t-t)) < 1e-10 for panel in panels)]
    if not times:
        return
    fig, axes = plt.subplots(len(panels), len(times), figsize=(11.4, 5.8), layout="constrained", squeeze=False)
    for row, panel in enumerate(panels):
        tr = panel.tr
        groups = {g["name"]: slice(g["start"], g["start"]+g["count"]) for g in tr.info["groups"]}
        rail_z = tr.data["x_ref"][groups["rail_0"], 2]
        foam = groups["sponge"]
        mass = tr.data["mass"][foam]
        arm = "With surface tension" if tr.info["arm_id"] == "with_surface_tension" else "No surface tension"
        for col, time_s in enumerate(times):
            idx = int(np.abs(tr.t-time_s).argmin())
            frame = tr.frame(idx)
            ax = axes[row, col]
            panel.draw(ax, frame, "yz", [[-.014, -.003, -.013], [.014, .023, .029]], label=False)
            z = frame.x[foam, 2]
            beyond = (z < rail_z.min()) | (z > rail_z.max())
            for end in (rail_z.min(), rail_z.max()):
                ax.axvline(end*1000, color="#574592", lw=.85, ls="--", zorder=5)
            ax.set_xlabel(f"Sponge mass past either end   {100*mass[beyond].sum()/mass.sum():.1f}%", fontsize=9)
            if col == 0:
                ax.set_ylabel(arm+"\nHeight (mm)", fontsize=10)
            if row == 0:
                ax.set_title(f"{time_s*1000:.0f} ms", fontsize=11)
    fig.suptitle("Finite rail ends in longitudinal view     ·     open front toward +Z (right)", fontsize=13)
    fig.savefig(out/"rail_end_views.png", dpi=165)
    plt.close(fig)


def figure(runs, out):
    records = [trace(run) for run in runs]
    panel, tagged, first, _, _, _ = records[0]
    if panel.tr.info["arm_id"] != "with_surface_tension":
        raise ValueError("Pass the surface-tension run first")
    stages = read_json(runs[0]/"case_bundle/case.json")["stages"]
    start = sum(s["duration_s"] for s in stages[:2])
    # Both main cameras use the same stored frame, chosen from the 2 ms review clock.
    times = np.arange(start+.002, panel.tr.t[-1]+1e-12, .002)
    mass = panel.tr.data["mass"][:panel.tr.nf]
    def pulse(mask):
        return np.array([mass[mask & (np.abs(first-t) <= .002)].sum() for t in times])
    tagged_pulses = pulse(tagged)
    weights = tagged_pulses if tagged_pulses.max() > 0 else pulse(np.ones_like(tagged))
    t = float(times[weights.argmax()])
    fig, axes = plt.subplots(1,2,figsize=(9.2,4.3),layout="constrained")
    result = []
    for ax, (p,tag,cross,well,plane,chamber) in zip(axes, records):
        idx = int(np.abs(p.tr.t-t).argmin())
        if abs(p.tr.t[idx]-t) > 1e-10:
            raise ValueError("Selected time is missing in one trajectory")
        f = p.tr.frame(idx)
        p.draw(ax,f,"xy",np.array([[-.0125,-.0007,-.011],[.0125,.018,.011]]),label=False)
        x = f.x[:p.tr.nf]
        opt = read_json(p.tr.path.parent/"case_bundle/case.json")["probes"]["sponge_squeeze"]
        free = tag & (x[:,1] < opt["rack_bottom_y_m"]) & (x[:,1] > opt["well_lip_y_m"])
        free &= (np.abs(x[:,(0,2)]) <= chamber).all(axis=1)
        ax.scatter(x[free,0]*1000,x[free,1]*1000,s=4.,color="#432686",linewidths=0,zorder=6)
        ax.axhline(plane*1000,color="#543889",ls="--",lw=.8,zorder=7)
        m = p.tr.data["mass"][:p.tr.nf]
        at_pulse = m[tag & (np.abs(cross-t) <= .002)].sum()
        arm = p.tr.info["arm_id"]
        ax.set_title("With surface tension" if arm=="with_surface_tension" else "No surface tension",fontsize=12)
        ax.set_xlabel(f"Tagged first crossings in 4 ms: {at_pulse*1e6:.2f} mg",fontsize=10)
        result.append(dict(arm=arm,tagged_mass_kg=float(m[tag].sum()),pulse_tagged_kg=float(at_pulse),
                           tagged_ever_in_well_kg=float(m[tag & np.isfinite(well)].sum()),
                           tagged_ever_crossed_mid_chamber_kg=float(m[tag & np.isfinite(cross)].sum())))
    axes[0].set_ylabel("Height (mm)")
    fig.suptitle(f"Rain-end pore tracers in the lower chamber  ·  {t*1000:.0f} ms",fontsize=14)
    out.mkdir(parents=True,exist_ok=True)
    fig.savefig(out/"drainage_tracers.png",dpi=160)
    plt.close(fig)
    save_json(out/"drainage_tracers.json",dict(frame_s=t,half_window_s=.002,crossing_plane_y_m=plane,runs=result))
    rail_end_views([record[0] for record in records], out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("with_tension", type=Path)
    cli.add_argument("without_tension", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    figure([args.with_tension.resolve(),args.without_tension.resolve()],args.out.resolve())
