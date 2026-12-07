"""Measure how much geometric pair curvature remains after combining the three S90 potentials."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from sphbench.drop_physics import _kernel, _slope


def kernel_second_derivative(distance, support):
    q = distance / support
    shape = np.where(q < .5, 36*q - 12, np.where(q < 1, 12*(1 - q), 0.))
    return 8*shape / (np.pi*support**5)


def projected_traces(positions, mass, physics):
    dx = physics["diameter"]
    support = physics["surface_support_ratio"]*dx
    cutoff = physics["repulsion_cutoff_ratio"]*dx
    volume = mass / physics["rho0"]
    i, j = cKDTree(positions).query_pairs(max(2*dx, support, cutoff), output_type="ndarray").T
    distance = np.linalg.norm(positions[j] - positions[i], axis=1)

    def volume_sum(radius):
        weight = _kernel(distance, radius)
        return (volume*_kernel(0, radius)
                + np.bincount(i, weights=volume[j]*weight, minlength=len(mass))
                + np.bincount(j, weights=volume[i]*weight, minlength=len(mass)))

    layers = int(np.ceil(support / dx))
    grid = np.indices((2*layers + 1,)*3) - layers
    normalization = _kernel(dx*np.linalg.norm(grid, axis=0), support).sum()*dx**3
    deficit = np.maximum(0, 1 - physics["surface_deficit_deadzone"] - volume_sum(support)/normalization)
    surface_slope = (physics["surface_tension"]*physics["surface_area_scale"]*volume/dx
                     * deficit/np.hypot(deficit, physics["surface_smoothing"]))
    surface_pair = -(surface_slope[i]*volume[j] + surface_slope[j]*volume[i]) / normalization
    excess = np.maximum(0, volume_sum(2*dx) - 1)
    bulk_slope = volume*physics["bulk_modulus"]*np.where(excess < .002, excess**2/.004, excess - .001)
    bulk_pair = bulk_slope[i]*volume[j] + bulk_slope[j]*volume[i]
    repulsion_pair = physics["repulsion_modulus"]*2*mass[i]*volume[j]/(mass[i] + mass[j])
    t = distance/cutoff
    gap = np.maximum(1 - t, 0.)

    radial = np.array([
        surface_pair*kernel_second_derivative(distance, support),
        bulk_pair*kernel_second_derivative(distance, 2*dx),
        repulsion_pair*2*gap*(1+t+t*t)/(3*t**3*cutoff**2),
    ])
    tangential = np.array([
        surface_pair*_slope(distance, support)/distance,
        bulk_pair*_slope(distance, 2*dx)/distance,
        -repulsion_pair*gap**2*(1+2*t)/(3*t*t*cutoff*distance),
    ])
    # Each bond has one radial eigenvalue and two equal tangential eigenvalues.
    per_term = np.maximum(0, radial).sum() + 2*np.maximum(0, tangential).sum()
    combined = np.maximum(0, radial.sum(axis=0)).sum() + 2*np.maximum(0, tangential.sum(axis=0)).sum()
    return per_term, combined


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="a completed free-drop run")
    run = parser.parse_args().run
    case = json.loads((run/"case_bundle/case.json").read_bytes())
    raw = run/"native_raw/advance"
    mass = np.fromfile(raw/"input/mass.bin", "<f8")
    positions = np.memmap(raw/"accepted_x.f64", mode="r", dtype="<f8").reshape(-1, len(mass), 3)
    with (raw/"steps.csv").open(newline="") as stream:
        steps = list(csv.DictReader(stream))
    print("accepted_index,time_ms,per_term_trace_N_m,combined_trace_N_m,ratio")
    for frame in (0, 1, len(positions)//2, len(positions)):
        if frame:
            state = positions[frame-1]
            time_ms = 1000*float(steps[frame-1]["time_end_s"])
        else:
            state = np.fromfile(raw/"input/x_initial.bin", "<f8").reshape(-1, 3)
            time_ms = 0.
        separate, combined = projected_traces(state, mass, case["physics"])
        print(f"{frame},{time_ms:.8g},{separate:.10g},{combined:.10g},{combined/separate:.10g}")
