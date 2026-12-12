"""Draw measured particle centres, cloth samples and time histories."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(curves, shots, path):
    navy, blue, orange, gray = "#163754", "#007f9e", "#ce532d", "#6f7985"
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.7), layout="constrained")
    fig.get_layout_engine().set(w_pad=.10, h_pad=.08, hspace=.03)
    fig.suptitle("libWetCloth    /    Drop impact on a suspended sheet", x=.02, ha="left",
                 fontsize=16, color=navy, weight="bold")
    for ax in axes.flat:
        ax.tick_params(colors="#4d6376", labelsize=8.5, length=0, pad=5)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dfe8ed", lw=.7)
    for col, (step, (cloth, liquid)) in enumerate(shots["native"].items()):
        ax = axes[0, col]
        ax.set_facecolor("#f2f7fa")
        ax.set_aspect("equal")
        ax.set(xlim=(-76, 76), ylim=(-45, 80), xticks=[-60, -30, 0, 30, 60],
               yticks=[-40, -20, 0, 20, 40, 60, 80], xlabel="x  (mm)")
        if not col:
            ax.set_ylabel("y  (mm)")
        # A single common front projection. No surface reconstruction or ID matching.
        ax.scatter(cloth[:, 0] * 10, cloth[:, 1] * 10, s=.8, c=navy, alpha=.18, lw=0)
        ax.scatter(liquid[:, 0] * 10, liquid[:, 1] * 10, s=1, c=blue, alpha=.45, lw=0)
        ax.set_title(f"Native 90°    /    {curves['native'][step]['time_ms']:.0f} ms",
                     loc="left", fontsize=11, weight="bold", color=navy)
    t = np.asarray([r["time_ms"] for r in curves["native"]])
    for ax, field, title in zip(axes[1],
                                ("center_down_mm", "free_y_mm", "cloth_ul"),
                                ("Centre deflection  (mm ↓)", "Free liquid centroid  (mm ↑)",
                                 "Liquid in cloth  (µL)")):
        ax.set_title(title, loc="left", fontsize=11, weight="bold", color=navy, pad=10)
        ax.set(xlim=(0, t[-1]), xlabel="Time  (ms)", xticks=[0, 32, 64, 96, 128])
        if field == "center_down_mm":
            ax.plot(t, [r[field] for r in curves["dry"]], lw=1.6, ls=":", color=gray,
                    label="Dry cloth")
        if field == "free_y_mm":
            y0 = curves["native"][0][field]
            ax.plot(t, y0 - .5 * 9810 * (t / 1000) ** 2, lw=1.6, ls=":", color=gray,
                    label="Ballistic reference")
        ax.plot(t, [r[field] for r in curves["native"]], color=blue, lw=2.2, label="Native 90°")
        ax.plot(t, [r[field] for r in curves["wet"]], color=orange, lw=1.4, ls="--",
                label="40.8°")
        ax.legend(frameon=False, fontsize=8.5, loc="lower left" if field == "free_y_mm" else "upper left")
    fig.savefig(path, dpi=165)
    plt.close(fig)
