"""Wetting work on a prescribed P1 stretch with stationary liquid samples.

Run from the bench root with the native CPU adapter available. All DOFs are
controlled so subtracting the 90 degree actuator forces cancels the elastic,
inertial, viscous, pressure and liquid-gas terms at exactly the same poses.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.integrate import cumulative_trapezoid

from sphbench.adapters.native import Native
from sphbench.assets.fluid_sampler import sample_box
from sphbench.assets.geometry import box_tets, exterior, volumes
from sphbench.io import Paths, fingerprint, save_json, sha256


DX = 1e-3
L0 = 2 * DX
STEPS = 50
DT = 1e-4
STRETCH = np.linspace(1., 1.5, STEPS + 1)
SPEED = L0 * (STRETCH[-1] - 1) / (STEPS * DT)  # full clamp separation rate
ANGLES = (90, 60, 120)
AREAS = ("current", "reference")
WIDTHS = (4, 2)
FD_STEP = 1e-5  # perturbation of dimensionless stretch
PHYSICS = dict(diameter=DX, rho0=1000., surface_tension=.072, surface_support_ratio=3.,
               nu=1e-6, bulk_modulus=200000., repulsion_modulus=50000., gravity=0.,
               solid_contact_model="material", friction=0., dhat=.3*DX, dt=DT, steps=STEPS)


def fixture(width):
    """Width in particle spacings. Only the two top triangles carry contrast."""
    r = width * DX / 2
    liquid = sample_box([[-r, 0., -r], [r, 2*DX, r]], DX)
    wall, tet = box_tets([-L0/2, -DX, -DX], [L0/2, 0., DX])
    tri = exterior(tet)
    coating = np.all(wall[tri, 1] == 0., axis=1)
    nf = len(liquid.x)
    x = np.vstack([liquid.x, wall])
    mass = np.zeros(len(x))
    mass[:nf] = liquid.particle_mass(PHYSICS["rho0"])
    density = np.full(len(tet), 1000.)
    np.add.at(mass[nf:], tet.ravel(), np.repeat(volumes(wall, tet) * density / 4, 4))
    return dict(x_ref=x, x_initial=x, v_initial=np.zeros_like(x), mass=mass,
                fixed=np.ones(len(x), "u1"), body_id=(np.arange(len(x)) >= nf).astype("<i8"),
                tets=tet+nf, surface=tri+nf, surface_material=coating.astype("<i8"),
                tet_density=density, tet_young=np.full(len(tet), 3000.), tet_poisson=np.full(len(tet), .35))


def close(value, target, tol, label):
    error = float(np.max(np.abs(np.asarray(value) - target)))
    if not np.isfinite(error) or error > tol:
        raise ValueError(f"{label} error {error:g} exceeds {tol:g}")
    return error


def invoke(cpu, job, *args):
    result = subprocess.run([cpu.exe, "--backend", "cpu", *args], env=cpu.env, cwd=job,
                            timeout=60, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"CPU adapter failed in {job}: {(result.stderr or result.stdout)[-800:]}")
    return result.stdout


def check_path(job, audit, x, nf):
    if (audit["completed_frames"] != STEPS or audit["accepted_segments"] != STEPS or
            any(audit[k] for k in ("fluid_solid_hits", "solid_solid_hits", "tet_segment_failures"))):
        raise ValueError("Incomplete or invalid geometry replay")
    close(audit["end_s"], STEPS * DT, 1e-14, "end time")
    close(audit["min_segment_det_F"], 1., 1e-12, "minimum determinant")
    # Equality at every endpoint suffices for the piecewise linear chords.
    expected = np.repeat(x[None], STEPS, axis=0)
    expected[:, nf:, 0] *= STRETCH[1:, None]
    actual = np.fromfile(job/"accepted_x.f64", "<f8").reshape(expected.shape)
    close(actual, expected, 1e-15, "prescribed pose")
    audit["min_vertical_clearance_m"] = float(actual[:, :nf, 1].min() - actual[:, nf:, 1].max())
    close(audit["min_vertical_clearance_m"], DX/2, 1e-15, "liquid clearance")


def frozen(cpu, inputs, job, x, nf, stretch):
    """The CPU frozen export isolates the unscaled wetting potential in SI."""
    pose = x.copy()
    pose[nf:, 0] *= stretch
    pose.tofile(job/"x_k.bin")
    pose.tofile(job/"target.bin")
    np.zeros_like(x).tofile(job/"v.bin")
    invoke(cpu, job, "--freeze-operators", inputs, job, job, job/"operators")
    wet = job/"operators"/"wetting"
    energy, = np.fromfile(wet/"energy.f64", "<f8")
    force = -np.fromfile(wet/"gradient.f64", "<f8").reshape(x.shape)
    close(force.sum(0), 0., 1e-15, "internal force")
    close(np.cross(pose, force).sum(0), 0., 1e-18, "internal moment")
    sides = force[nf:, 0].reshape(2, 4).sum(1)
    return energy, sides


def run_arm(cpu, inputs, arrays, area, angle):
    x = arrays["x_ref"]
    nf = int((arrays["body_id"] == 0).sum())
    job = inputs.parent / f"{area}_{angle}"
    job.mkdir()
    cfg = dict(PHYSICS, equilibrium_angles=[90., angle], wetting_reference_area=area == "reference")
    (job/"physics.ini").write_text("".join(
        f"{k}={v if isinstance(v, str) else json.dumps(v)}\n" for k, v in cfg.items()), encoding="ascii")
    dimensions = [len(x), nf, len(arrays["tets"]), len(arrays["surface"]), STEPS, 1, 0, 0]
    (job/"adapter.txt").write_text(" ".join(map(str, dimensions)), encoding="ascii")
    close(x[nf:, 0], np.repeat([-L0/2, L0/2], 4), 0., "clamp ordering")
    (job/"prescribed_supports.txt").write_text(
        f"1 {nf} 4 {-SPEED/2} 0 0 0 0 0\n1 {nf+4} 4 {SPEED/2} 0 0 0 0 0\n", encoding="ascii")
    (job/"material_trace.txt").touch()
    invoke(cpu, job, inputs, job)
    audit = json.loads(invoke(cpu, job, "--audit-material-geometry", inputs, job))
    check_path(job, audit, x, nf)
    supports = np.genfromtxt(job/"support_motion.csv", delimiter=",", names=True).reshape(STEPS, 2, 4)
    close(supports["node"], np.arange(nf, nf+8).reshape(2, 4), 0., "actuator IDs")
    close(supports["time_end_s"], np.arange(1, STEPS+1)[:, None, None]*DT, 1e-14, "actuator clock")
    # Negative actuator forces give internal loads. Keep left and right separately.
    loads = -supports["fx_N"].sum(axis=2)
    # A central difference at the midpoint uses the same frozen visibility.
    mid = STRETCH[STEPS//2]
    em, ep = (frozen(cpu, inputs, job, x, nf, mid + h)[0] for h in (-FD_STEP, FD_STEP))
    probes = {}
    for i in (0, STEPS//2, STEPS):
        probes[i] = frozen(cpu, inputs, job, x, nf, STRETCH[i])
    q = (em - ep) / (2 * FD_STEP * L0)
    left, right = probes[STEPS//2][1]
    audit["midpoint_fd_error_N"] = close(q, (right - left)/2, 1e-12, "energy derivative")
    return loads, probes, audit


def measure(loads, neutral, probes):
    sides = np.vstack([probes[0][1], loads - neutral])
    close(sides.sum(axis=1), 0., 1e-14, "opposing axial loads")
    q = (sides[:, 1] - sides[:, 0]) / 2
    work = cumulative_trapezoid(q, L0*STRETCH, initial=0.)
    samples = []
    for i, (energy, direct) in probes.items():
        err = close(sides[i], direct, 1e-14, "actuator difference vs wetting gradient") if i else None
        residual = close(work[i], probes[0][0] - energy, 2e-12, "work vs energy drop")
        samples.append(dict(stretch=STRETCH[i], energy_J=energy, Q_N=q[i], work_J=work[i],
                            frozen_Q_N=(direct[1]-direct[0])/2,
                            gradient_error_N=err, work_error_J=residual))
    return q, work, samples


def check_pairs(curves):
    for area in AREAS:
        for index in (0, 1):
            close(curves[area, 90][index], 0., 1e-15, "neutral coating")
            close(curves[area, 60][index], -curves[area, 120][index], 1e-14, "angle reversal")
    # Top-face area ratio is lambda. With liquid positions fixed,
    # E_current = lambda E_reference and Q_current = lambda Q_reference - E_reference/L0.
    for angle in ANGLES:
        current, reference = (curves[a, angle][2] for a in AREAS)
        for c, r in zip(current, reference, strict=True):
            close(c["energy_J"], c["stretch"]*r["energy_J"], 1e-18, "area scaling")
            close(c["Q_N"], c["stretch"]*r["Q_N"] - r["energy_J"]/L0, 1e-14, "area variation")
    if curves["current", 60][2][0]["energy_J"] >= 0:
        raise ValueError("Hydrophilic top face must have nonzero coverage")


def experiment(cpu, root, width):
    arrays = fixture(width)
    inputs = root/f"width_{width}"/"input"
    inputs.mkdir(parents=True)
    for key, data in arrays.items():
        data.tofile(inputs/(key+".bin"))
    hashes = {p.name: sha256(p) for p in inputs.glob("*.bin")}
    curves, arms = {}, []
    neutral_control = None
    for area in AREAS:
        runs = {angle: run_arm(cpu, inputs, arrays, area, angle) for angle in ANGLES}
        neutral = runs[90][0]
        if neutral_control is not None:
            close(neutral, neutral_control, 1e-14, "neutral actuator control")
        neutral_control = neutral
        for angle, (loads, probes, audit) in runs.items():
            curves[area, angle] = measure(loads, neutral, probes)
            arms.append(dict(area=area, angle_deg=angle, audit=audit, probes=curves[area, angle][2]))
    check_pairs(curves)
    return curves, dict(width_dx=width, particles=2*width**2, input_sha256=fingerprint(hashes), arms=arms)


def plot(results, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    colors = {60: "#007575", 120: "#bd4825", 90: "#68798b"}
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.1), sharex=True)
    for j, (width, curves) in enumerate(results.items()):
        axes[0, j].set_title(f"{width} × 2 × {width} stationary liquid samples", fontsize=12)
        for i, scale in enumerate((1e6, 1e9)):
            ax = axes[i, j]
            for (area, angle), values in curves.items():
                if angle == 90 and area == "reference":
                    continue
                ax.plot(STRETCH, values[i]*scale, color=colors[angle],
                        ls="-" if area == "current" else "--", lw=1.9 if angle != 90 else 1.)
                # Direct potential/gradient probes are independent of the traced support forces.
                if angle != 90:
                    samples = values[2]
                    y = [s["frozen_Q_N"] if i == 0 else samples[0]["energy_J"]-s["energy_J"] for s in samples]
                    ax.scatter([s["stretch"] for s in samples], np.array(y)*scale,
                               s=20, facecolor="white", edgecolor=colors[angle], zorder=3)
            ax.set_xticks(np.arange(1., 1.51, .1))
            ax.grid(color="#dee4ec", lw=.65)
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_ylabel(["Wetting force Q (µN)", "Wetting work (nJ)"][i])
        axes[1, j].set_xlabel("Stretch λ")
    keys = [Line2D([], [], color=c, label=f"{a}°", lw=2.5) for a, c in colors.items()]
    keys.extend(Line2D([], [], color="#303f51", ls=ls, label=area.title()+" area")
                for area, ls in zip(AREAS, ("-", "--"), strict=True))
    keys.append(Line2D([], [], color="#303f51", marker="o", mfc="white", ls="", label="Frozen probe"))
    fig.legend(handles=keys, ncol=len(keys), loc="upper center", frameon=False, columnspacing=1.3)
    fig.tight_layout(rect=[0, 0, 1, .935])
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Destination for JSON, CSV and plot")
    out = parser.parse_args().out
    paths = Paths()
    cpu = Native(paths, "cpu")
    version = cpu.check_available()
    version.pop("executable")
    work = paths.runs / "area_work"
    work.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(dir=work))
    os.environ["MPLCONFIGDIR"] = str(work/"matplotlib")
    summary = dict(solver=version, physics=PHYSICS, wall_size_xyz_m=[L0, DX, 2*DX],
                   wall_tetrahedra=6, wall_young_Pa=3000., wall_poisson=.35, wall_density_kg_m3=1000.,
                   separation_speed_m_s=SPEED, fd_step_stretch=FD_STEP,
                   scope="Prescribed stretch with stationary fluid. No free DOFs or eligible solid-solid pairs.",
                   coating="Only top triangles use angle_deg. Other faces remain at 90 degrees.",
                   force="Positive Q assists stretch. Initial force from frozen gradient. Later forces from "
                         "negative actuator load differences against 90 degrees, (right - left)/2.",
                   work="Trapezoidal integral of Q over clamp separation. Check against E_wet(1) - E_wet(lambda).",
                   fixtures=[])
    results = {}
    for width in WIDTHS:
        results[width], row = experiment(cpu, root, width)
        summary["fixtures"].append(row)
    if sha256(cpu.exe) != version["executable_sha256"]:
        raise RuntimeError("CPU executable changed during the experiment")
    out.mkdir(parents=True, exist_ok=True)
    with (out/"area_work.csv").open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("width_dx", "area", "angle_deg", "stretch", "Q_N", "work_J"))
        for width, curves in results.items():
            for (area, angle), (q, work_j, _) in curves.items():
                writer.writerows((width, area, angle, stretch, force, work_value)
                                 for stretch, force, work_value in zip(STRETCH, q, work_j, strict=True))
    plot(results, out/"area_work.png")
    save_json(out/"area_work.json", summary)
    print(f"Validated {len(WIDTHS)*len(AREAS)*len(ANGLES)} arms. Raw CPU traces in {root}")


if __name__ == "__main__":
    main()
