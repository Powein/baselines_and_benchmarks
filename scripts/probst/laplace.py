"""Independent Eq. 29 pressure check. Writes fresh standalone inputs, raw outputs and CSV."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np

from sphbench.io import Paths, save_json, sha256
from sphbench_probst import Probst


def sphere(solver, root, layers, h_um=None, tighter=False):
    # Each occupied lattice site has its full rest volume including at the edge.
    lattice = np.indices([2*layers+1]*3).reshape(3, -1).T - layers
    lattice = lattice[(lattice**2).sum(axis=1) <= layers**2]
    n = len(lattice)
    fixed = h_um is None
    h = 1.25e-3*(4*np.pi/(3*n))**(1/3) if fixed else h_um*1e-6
    x = h*lattice
    rho0, gamma, nu = 1000., .072, 1.e-6
    radius = h*(3*n/(4*np.pi))**(1/3)
    analytic = 2*gamma/radius
    dt = 6.25e-5 if fixed else .2*np.sqrt(rho0*h**3/gamma)
    steps = 576 if fixed else 300
    tol_p, tol_f = (1.e-5, 1.e-4) if tighter else (1.e-4, 1.e-3)
    label = "r1250" if fixed else f"h{h_um}"
    work = root/f"{label}_n{n}{'_tight' if tighter else ''}"
    work.mkdir(parents=True, exist_ok=False)
    np.stack([x, np.zeros_like(x)]).astype("<f8").tofile(work/"initial.bin")
    (work/"config.txt").write_text(f"{n} {steps} 1 500 {dt} {h} {rho0} {nu} {gamma} 0 {tol_p} {tol_f}\n",
                                   encoding="ascii")
    subprocess.run([solver.exe], env=solver._env(), cwd=work, check=True, timeout=180)
    log = np.genfromtxt(work/"steps.csv", delimiter=",", names=True)
    frames = np.memmap(work/"frames.bin", dtype="<f8", mode="r").reshape(-1, 8*n)
    if (len(log) != steps or len(frames) != steps+1 or not np.isfinite(frames).all()
            or np.any(frames[:, 7*n:] < 0) or log["complementarity"].max() > tol_p
            or log["force_scaled"].max() > tol_f):
        raise ValueError(f"Invalid pressure history: {work}")
    pressure = frames[1:, 7*n:].mean(axis=1)
    np.testing.assert_allclose(pressure, log["mean_pressure_Pa"], rtol=1.e-11, atol=1.e-12)
    tail = pressure[4*steps//5:]
    kinetic = log["kinetic_J"][4*steps//5:]
    return dict(n=n, h_um=h*1e6 if fixed else h_um, layers=layers, radius_mm=1.e3*radius,
                dt_s=dt, duration_s=steps*dt,
                tol_p=tol_p, tol_st=tol_f, target_Pa=analytic, tail_mean_Pa=tail.mean(),
                tail_std_Pa=tail.std(), relative_error=tail.mean()/analytic-1,
                tail_rms_speed_m_s=np.sqrt(2*kinetic.mean()/(n*rho0*h**3)),
                peak_complementarity=log["complementarity"].max(), peak_force_scaled=log["force_scaled"].max(),
                initial_sha256=sha256(work/"initial.bin"), steps_sha256=sha256(work/"steps.csv"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fixed-radius", action="store_true",
                        help="Use 1.25 mm rest-volume radius and the same 576 steps at all resolutions")
    args = parser.parse_args()
    solver = Probst(Paths())
    args.output.mkdir(parents=True, exist_ok=False)
    save_json(args.output/"version.json", solver.check_available())
    with (args.output/"laplace.csv").open("w", encoding="utf8", newline="") as f:
        cases = ([(layers, None, False) for layers in (3, 5, 7)] if args.fixed_radius else
                 [(3, 250, False), (5, 250, False), (7, 250, False),
                  (5, 150, False), (5, 400, False), (5, 250, True)])
        for i, (layers, h_um, tighter) in enumerate(cases):
            row = sphere(solver, args.output, layers, h_um, tighter)
            if not i:
                writer = csv.DictWriter(f, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
            print(layers, h_um, tighter, row["tail_mean_Pa"], row["target_Pa"], flush=True)


if __name__ == "__main__":
    main()
