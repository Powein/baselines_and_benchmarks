"""Compare pendular-bridge laws with W11 and predict isolated bridges at G3 scale."""
import argparse
import csv
from hashlib import sha256
from math import pi, radians
from pathlib import Path
import re
import tarfile

import numpy as np

from sphbench.io import save_json

from bridge_models import YoungLaplace, fitted_forces, rupture
from g3_inventory import CASE, endpoint, inventory
from hold import summarize


VOLUMES = (.001, .01, .05, .08)
MODELS = ("young_laplace", "willett", "bagheri")
GAP_FRACTIONS = np.arange(37)/40  # [0, 0.9] in 0.025 increments, including 0.5


def w11_markers(source):
    """Read plotted experiment symbols in Gladkyy & Schwarze Fig. 2.

    Parse only ASCII coordinates. No unpacking or execution of PostScript.
    The companion TeX labels fix main-panel tick positions and units.
    """
    digests = {
        "eps": "6e430b10276d0c3c8301de5ec524ce6ac1acb0d334de46806fea9812ef370fe4",
        "tex": "e64bbb3928338d9551a784b12992d4e7cbaee1d8228ad02ca579b713e87f50a5",
    }
    with tarfile.open(source, "r:gz") as tar:
        for ext, digest in digests.items():
            member = tar.getmember("willett_1a_1."+ext)
            if not member.isfile() or member.size > 100000:
                raise ValueError("Unexpected W11 source file")
            data = tar.extractfile(member).read()
            if sha256(data).hexdigest() != digest:
                raise ValueError("Expected Fig. 2 from arXiv:1403.7926v2")
            if ext == "eps":
                panel = data.split(b"3790 3444 TriU", 1)[0]  # exclude legend and insets
    markers = re.findall(rb"^(\d+) (\d+) TriU$", panel, re.MULTILINE)
    if len(markers) != 47:
        raise ValueError("Unexpected W11 experiment marker count")
    x, y = np.array(markers, dtype=float).T
    return (x-858)*250e-6/(4365-858), (y-704)*350e-6/(4497-704)


def metrics(reference, prediction):
    delta = prediction-reference
    return dict(mae_N=float(np.mean(abs(delta))), rmse_N=float(np.sqrt(np.mean(delta**2))),
                mape_percent=float(100*np.mean(abs(delta/reference))))


def forces(branch, radius, gamma, gaps):
    """Rows correspond to physical gaps. Columns use MODELS order."""
    result = []
    for d in gaps/radius:
        state = branch.at_gap(d)
        result.append((state.force, *fitted_forces(branch.volume, branch.theta, d)))
    return np.array(result)*2*pi*radius*gamma


def common_limit(branch):
    return min(branch.fold.gap, rupture(branch.volume, branch.theta))


def w11(source):
    # Table 1, row W11. 13.6 nanolitres, not microlitres.
    radius, gamma, volume = 2.381e-3, .0206, 13.6e-12
    branch = YoungLaplace(volume/radius**3, 0.)
    gaps, measured = w11_markers(source)
    limit = radius*common_limit(branch)
    keep = gaps <= GAP_FRACTIONS[-1]*limit
    values = forces(branch, radius, gamma, gaps[keep])
    report = dict(source="https://arxiv.org/src/1403.7926v2", figure=2, experiment="W11",
                  radius_m=radius, gamma_N_m=gamma, theta_deg=0., volume_m3=volume,
                  markers=len(gaps), scored=int(keep.sum()), max_scored_gap_m=float(gaps[keep].max()),
                  fold_m=radius*branch.fold.gap, rupture_m=radius*rupture(branch.volume, 0.),
                  errors={k: metrics(measured[keep], v) for k, v in zip(MODELS, values.T)})
    return report, (gaps, measured, keep, values)


def isolated(g3, inventories, volume):
    radius, gamma, theta = g3["radius_m"], g3["gamma_N_m"], radians(g3["theta_deg"])
    branch = YoungLaplace(volume, theta)
    refined = YoungLaplace(volume, theta, order=96)
    limit = common_limit(branch)
    gaps = GAP_FRACTIONS*limit*radius
    data = forces(branch, radius, gamma, gaps)
    # At prescribed V, dE/dD must equal the attraction. Check away from
    # the fold, where differentiating the inverse gap map is ill-conditioned.
    d, h = .5*limit, 1e-5*limit
    mid = branch.at_gap(d)
    derivative = (branch.at_gap(d+h).energy-branch.at_gap(d-h).energy)/(2*h)
    fit_limit = rupture(volume, theta)
    report = dict(volume_over_R3=volume, volume_m3=volume*radius**3,
                  fold_m=branch.fold.gap*radius, rupture_m=fit_limit*radius,
                  rupture_error_percent=100*(fit_limit/branch.fold.gap-1),
                  neck_diameter_at_fold_m=2*branch.fold.neck*radius,
                  contact_N=dict(zip(MODELS, data[0])),
                  half_common_gap_m=d*radius, half_common_gap_N=dict(zip(MODELS, data[GAP_FRACTIONS == .5][0])),
                  errors_vs_yl={k: metrics(data[:, 0], v) for k, v in zip(MODELS[1:], data.T[1:])},
                  sampling={row["resolution"]: dict(
                      equivalent_particles=volume*radius**3/row["particle_volume_m3"],
                      fold_neck_diameter_over_dx=2*branch.fold.neck*radius/row["dx_m"])
                      for row in inventories if row["arm"] == g3["arm"]},
                  checks=dict(energy_force_relative=abs(derivative/(2*pi*mid.force)-1),
                              volume_relative=abs(mid.volume/volume-1),
                              fold_refinement_relative=abs(refined.fold.gap/branch.fold.gap-1),
                              force_refinement_relative=abs(refined.at_gap(d).force/mid.force-1)))
    if max(report["checks"].values()) > 1e-7:
        raise ValueError(f"Young-Laplace verification failed at V/R^3={volume}")
    return report, np.column_stack((np.full(len(gaps), volume), gaps, data))


def plot(out, table, experiment, holds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 1 + (experiment is not None), squeeze=False,
                             figsize=(10.5 if experiment else 5.3, 4.0), layout="constrained")
    colors = ("#17364e", "#cf5f1c", "#008370")
    labels = ("Young–Laplace", "Willett reduced", "Bagheri et al.")

    def curves(ax, gaps, values):
        for i, line in enumerate(("-", "--", "-.")):
            ax.plot(gaps, values[:, i], line, color=colors[i], label=labels[i], lw=1.9)
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", alpha=.22)
        ax.legend(frameon=False, fontsize=9)

    if experiment is not None:
        gaps, measured, keep, values = experiment
        ax = axes[0, 0]
        ax.scatter(gaps[keep]*1e6, measured[keep]*1e6, s=19, marker="o", edgecolors="#313338",
                   facecolors="none", label="W11 experiment", zorder=4)
        ax.scatter(gaps[~keep]*1e6, measured[~keep]*1e6, s=20, marker="x", color="#929598",
                   label="Outside scoring interval")
        curves(ax, gaps[keep]*1e6, values*1e6)
        ax.set(title="W11  ·  13.6 nL, 0°", xlabel="Surface gap (µm)", ylabel="Attraction (µN)")
    ax = axes[0, -1]
    chosen = table[table[:, 0] == .05]
    for dt, symbol, color in zip(sorted({r["outer_dt_s"] for r in holds}, reverse=True),
                                 ("s", "D"), ("#aa2872", "#7241ab")):
        selected = [r for r in holds if r["outer_dt_s"] == dt]
        ax.errorbar([r["gap_m"]*1e3 for r in selected], [r["tail_mean_N"]*1e3 for r in selected],
                    yerr=[r["tail_std_N"]*1e3 for r in selected], fmt=symbol, color=color, ms=5,
                    capsize=3, zorder=5, label=f"Joint CPU · {dt*1e3:g} ms")
    curves(ax, chosen[:, 1]*1e3, chosen[:, 2:]*1e3)
    ax.set(title="G3 scale  ·  isolated bridge, V/R³ = 0.05",
           xlabel="Surface gap (mm)", ylabel="Attraction (mN)")
    fig.savefig(out/"bridge.pdf")
    fig.savefig(out/"bridge.png", dpi=180)
    plt.close(fig)


def compare(out, source=None, runs=(), hold_runs=()):
    out.mkdir(parents=True, exist_ok=True)
    rows = [inventory("thin_liquid", resolution) for resolution in ("base", "standard", "fine")]
    rows += [inventory(arm, "standard") for arm in ("thick_liquid", "no_wetting")]
    g3 = next(row for row in rows if row["arm"] == "thin_liquid" and row["resolution"] == "standard")
    if any(any(row[k] != g3[k] for k in ("radius_m", "gamma_N_m", "theta_deg")) for row in rows[:3]):
        raise ValueError("Reference parameters differ across resolutions")
    reports, curves = zip(*(isolated(g3, rows, v) for v in VOLUMES))
    table = np.vstack(curves)
    holds = [summarize(run) for run in hold_runs]
    if len({r["executable_sha256"] for r in holds}) > 1:
        raise ValueError("Hold runs use different solver executables")
    result = dict(case=CASE, inventory=rows, collision_endpoints=[endpoint(run) for run in runs],
                  fixed_holds=holds,
                  isolated=dict(reference_arm=g3["arm"], resolution=g3["resolution"],
                                gap_samples=len(GAP_FRACTIONS), max_common_gap_fraction=GAP_FRACTIONS[-1],
                                predictions=reports))
    experiment = None
    if source is not None:
        result["w11"], experiment = w11(source)
    with (out/"isolated.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("volume_over_R3", "gap_m", *(k+"_N" for k in MODELS)))
        writer.writerows(table)
    plot(out, table, experiment, holds)
    save_json(out/"reference.json", result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--w11-source", type=Path, help="Local arXiv:1403.7926v2 source tar.gz")
    parser.add_argument("--collision-run", type=Path, action="append", default=[],
                        help="Optional completed G3 run, for applicability checks only")
    parser.add_argument("--hold-run", type=Path, action="append", default=[],
                        help="Optional complete, audited run produced by hold.py")
    args = parser.parse_args()
    compare(args.out, args.w11_source, args.collision_run, args.hold_run)
