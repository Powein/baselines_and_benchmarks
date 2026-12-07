"""Collect the matched free-drop measurements and draw the actual 36 ms slices."""
import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from sphbench.io import read_json
from sphbench.trajectory import Trajectory

from calibrate import LAWS, ROOT, OUT
from replay import drop_result, source_arm


def output_csv(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w",newline="",encoding="utf8") as f:
        writer = csv.DictWriter(f,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def references(name, arm):
    if name == "Before":
        return source_arm("g1_cube_to_sphere",arm), dict(model="deficit",cutoff=.8,deadzone=0)
    if name in ("A","B"):
        variant = "cutoff" if name == "A" else "short"
        return ROOT/"runs/phase2_gate"/f"{variant}_{arm}_0_36", dict(model="deficit",cutoff=1.,deadzone=0)
    return OUT/f"{name}_{arm}_0_36", read_json(OUT/f"{name}_calibration.json")


def figure(sets, path):
    fig, axes = plt.subplots(2,len(sets),figsize=(2.1*len(sets),4.1),sharex=True,sharey=True,layout="constrained")
    for j,name in enumerate(sets):
        for row,arm in enumerate(("standard","high_gamma")):
            run,_ = references(name,arm)
            tr = Trajectory(run/"standard_trajectory")
            x = tr.frame(-1).x[:tr.nf]
            dx = read_json(run/"case_bundle/case.json")["physics"]["diameter"]
            centered = (x-np.average(x,axis=0,weights=tr.data["mass"][:tr.nf]))/dx
            slice_ = centered[np.abs(centered[:,2])<=.5]
            ax = axes[row,j]
            ax.scatter(slice_[:,0],slice_[:,1],c="#195474",s=6.5,edgecolors="none")
            ax.set(xlim=(-7,7),ylim=(-7,7),aspect="equal",xticks=(-6,0,6),yticks=(-6,0,6))
            ax.tick_params(length=2,labelsize=8)
            if row==0:
                ax.set_title(name,fontsize=11)
            if j==0:
                ax.set_ylabel((r"$\gamma$" if row==0 else r"$2\gamma$")+"\n"+r"$y/\Delta x$",fontsize=10)
    fig.supxlabel(r"$x/\Delta x$",fontsize=10)
    fig.savefig(path,dpi=180)
    plt.close(fig)


def main(candidates):
    destination = ROOT/"docs/archive/surface_followup"
    destination.mkdir(exist_ok=True)
    rows = []
    for name in ("Before","A","B",*candidates):
        for arm in ("standard","high_gamma"):
            run, law = references(name,arm)
            if name in LAWS and not (run/"drop_result.json").exists():
                raise RuntimeError(f"Incomplete native window: {run}")
            data = drop_result(run,law)
            case = read_json(run/"case_bundle/case.json")["physics"]
            rows.append(dict(name=name,arm=arm,model=law["model"],support_dx=case["surface_support_ratio"],
                             cutoff_dx=law["cutoff"],deadzone=law["deadzone"],cA=case["surface_area_scale"],**data))
            if name in ("Before","A","B"):
                archived = read_json(run/"summary.json")["final_central_virial_pressure_Pa"]
                if abs(data["pressure_Pa"]-archived)>2e-9:
                    raise ValueError(f"{run} does not reproduce the recorded mechanical pressure")
            elif data["max_particle_change_kg"] or any(data[k] for k in ("fluid_solid_hits","solid_solid_hits","tet_segment_failures")):
                raise ValueError(f"Native invariant audit failed in {run}")
    output_csv(destination/"drops.csv",rows)
    calibrations = []
    for name in candidates:
        cfg = read_json(OUT/f"{name}_calibration.json")
        for fd in cfg["finite_difference"]:
            p,r,s = cfg["contributions_over_gamma"]
            calibrations.append(dict(name=name,model=cfg["model"],cA=cfg["cA"],bulk_work=p,repulsion_work=r,
                surface_work=s,relaxed_ratio=cfg["tension_over_gamma"],strain=fd["strain"],fd_ratio=fd["ratio"],
                max_projected_gradient=fd["max_projected_gradient"],
                energy_gradient_FD_abs_error=cfg["directional_gradient_error"]))
    output_csv(destination/"planar.csv",calibrations)
    figure(("Before",*candidates),destination/"free_drop_slices.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidates",choices=LAWS,nargs="+")
    main(parser.parse_args().candidates)
