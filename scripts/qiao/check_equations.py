"""Evaluate the published PySPH equation methods on selected recorded PEC midpoints.

Only the class definitions of a checksum-pinned source file are loaded.
Caller supplies the unmodified ContactAngle_on_solid.py from Zenodo 21404140.
"""
import argparse
import ast
import inspect
from operator import itemgetter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from sphbench.io import read_json, save_json, sha256
from sphbench.trajectory import Trajectory


DIGEST = "6a0e2c487535ab86ad3c1a4c6f63d42083e25490b15235bda29ae81b91b96806"


def reference(path):
    if sha256(path) != DIGEST:
        raise ValueError("Use the unmodified Zenodo 21404140 source")
    tree = ast.parse(path.read_text(encoding="utf8"))
    names = {"TwoKernel", "SolidWallPressureBC", "TaitEOS", "ContinuityEquationF", "MomentumEquation_N",
             "Adhesion", "ME_Pressure", "ME_Pressure2", "ME_ViscosityGravity", "XSPHCorrection"}
    tree.body = [node for node in tree.body if isinstance(node, ast.ClassDef) and node.name in names]

    class Equation:
        def __init__(self, dest, sources):
            pass

    scope = dict(Equation=Equation, M_1_PI=1/np.pi, declare=lambda _: [0.]*3)
    exec(compile(tree, str(path), "exec"), scope)
    return scope


def gather(method):
    get = itemgetter(*inspect.signature(method).parameters)
    return lambda context: method(*get(context))


def evaluate(ref, x, v, rho, q, selected):
    # The original driver is in mm, ms and g. Its pair formulas are homogeneous.
    # All calls use SI, a y-normal substrate and the case's gravity.
    n, d, r = len(x), q["dx_m"], q["cohesion_radius_m"]
    h, c = q["wendland_radius_m"], q["c_m_s"]
    nx, nz = q["ghost_extent_xz"]
    pad = np.indices((nx, 5, nz)).reshape(3, -1).T*d + q["origin_m"]
    pad[:, 1] -= 2*h
    xyz = np.vstack((x, pad))
    vel = np.vstack((v, np.zeros_like(pad)))
    N = len(xyz)
    fields = {k: np.zeros(N) for k in (
        "p cs wij au av aw ax ay az acx acy acz ahx ahy ahz apx apy apz arho dt_cfl dt_force").split()}
    fields.update(rho=np.r_[rho, np.full(len(pad), q["rho0_kg_m3"])], u=vel[:, 0], v=vel[:, 1],
                  w=vel[:, 2], m=np.r_[np.full(n, q["liquid_mass_per_particle_kg"]),
                                      np.full(len(pad), q["ghost_mass_kg"])])
    kernel = ref["TwoKernel"](3)
    ctx = {prefix+k: v for k, v in fields.items() for prefix in ("s_", "d_")}
    ctx.update(SPH_KERNEL=kernel, HIJ=h, EPS=.01*h*h)
    eos = gather(ref["TaitEOS"]("", [], q["rho0_kg_m3"], c, 7.).loop)
    for i in range(n):
        ctx.update(d_idx=i)
        eos(ctx)
    links = cKDTree(xyz).query_ball_point(x[selected], r)
    ghosts = sorted(set(j for group in links for j in group if j >= n))
    tree = cKDTree(x)
    bc = ref["SolidWallPressureBC"]("", [], gy=q["g_m_s2"])
    wall, normalize = gather(bc.loop), gather(bc.post_loop)
    for j in ghosts:
        ctx.update(d_idx=j)
        for i in tree.query_ball_point(xyz[j], r):
            delta = xyz[j]-x[i]
            ctx.update(s_idx=i, XIJ=delta, RIJ=np.linalg.norm(delta))
            wall(ctx)
        normalize(ctx)
    coeff = 8*q["sigma_N_m"]/q["M1_m"]
    visc = ref["ME_ViscosityGravity"]("", [], gy=q["g_m_s2"], mu=q["mu_Pa_s"])
    xsph = ref["XSPHCorrection"]("", [])
    continuity = ref["ContinuityEquationF"]("", [])
    bulk = [gather(eq.loop) for eq in [continuity, ref["MomentumEquation_N"]("", [], coeff),
                                       ref["ME_Pressure"]("", [], c, .08, 0.), visc, xsph]]
    boundary = [gather(eq.loop) for eq in [continuity, ref["Adhesion"]("", [], coeff*q["alpha_adh"]),
                                           ref["ME_Pressure2"]("", [], c, .08, 0.)]]
    for i, neighbors in zip(selected, links, strict=True):
        ctx.update(d_idx=i)
        for j in neighbors:
            delta = x[i]-xyz[j]
            dist = float(np.linalg.norm(delta))
            grad = np.zeros(3)
            kernel.gradient(delta, dist, h, grad)
            ctx.update(s_idx=j, XIJ=delta, VIJ=v[i]-vel[j], RIJ=dist, R2IJ=dist*dist, DWIJ=grad,
                       WIJ=kernel.kernel(delta, dist, h), RHOIJ1=2/(rho[i]+fields["rho"][j]))
            for equation in bulk if j < n else boundary:
                equation(ctx)
        gather(visc.post_loop)(ctx)
        gather(xsph.post_loop)(ctx)
    return np.column_stack([fields[key][selected] for key in "ax ay az au av aw arho".split()])


def crossing(ref, run):
    """Reconstruct the would-be PEC step without accepting or clipping it."""
    q = read_json(run/"native_raw/parameter_mapping.json")["native"]
    job = run/"native_raw"/read_json(run/"case_bundle/case.json")["stages"][0]["name"]
    n = q["nf"]
    def tail(name, width):
        return np.memmap(job/f"accepted_{name}.f64", dtype="<f8", mode="r").reshape(-1, width)[-2:]
    state = np.concatenate([tail(k, (n+4)*3).reshape(2,-1,3)[:, :n] for k in ("x","v")] +
                           [tail("rho", n)[:, :, None]], axis=2)
    pred = 1.5*state[1]-.5*state[0]
    ids = np.argsort(pred[:, 1])[:5]
    rhs = evaluate(ref, pred[:, :3], pred[:, 3:6], pred[:, 6], q, ids)
    y = state[-1, ids, 1]+q["substep_s"]*rhs[:, 1]
    floor = q["origin_m"][1]
    if min(np.min(pred[:, 1]), min(y)) >= floor:
        raise ValueError("No crossing found in the five closest predicted sites")
    return dict(run_id=run.name, attempted_step=read_json(run/"cost.json")["accepted_segments"]+1,
                predicted_min_gap_m=float(pred[:, 1].min()-floor), corrected_ids=ids.tolist(),
                corrected_gap_m=(y-floor).tolist(), last_accepted_min_gap_m=float(state[-1,:,1].min()-floor))


def check(ref, run):
    if read_json(run/"summary.json")["status"] == "partial":
        return crossing(ref, run)
    tr = Trajectory(run/"standard_trajectory")
    q = read_json(run/"native_raw/parameter_mapping.json")["native"]
    if tr.info["provenance"]["solver"] != "qiao26":
        raise ValueError("Only Qiao files contain PEC histories")
    n, dt = tr.nf, q["substep_s"]
    def state(k):
        return np.column_stack([tr.data[name][k, :n] for name in ("x","v","rho")])
    tests = []
    for j in [0, 1, len(tr.t)//3, len(tr.t)-2]:
        u = state(j)
        if j == 0:
            predicted = u
            job = run/"native_raw"/tr.info["stages"][0]["name"]
            rhs = np.fromfile(job/"initial_rhs.f64", "<f8").reshape(n, 7)
        else:
            # PEC predicts with the preceding midpoint derivative, which is the
            # difference between successive corrected states divided by dt.
            predicted = u+.5*(u-state(j-1))
            rhs = (state(j+1)-u)/dt
        near = np.argsort(predicted[:, 1])
        ids = np.unique(np.r_[near[:3], near[-1], near[n//2], np.argmax(abs(predicted[:, 3])),
                               np.argmax(predicted[:, 0]), np.argmax(predicted[:, 2])])
        exact = evaluate(ref, predicted[:, :3], predicted[:, 3:6], predicted[:, 6], q, ids)
        error = abs(exact-rhs[ids]).max(axis=0)
        # For j>0, subtracting successive O(1000) densities loses several digits.
        if not np.all(error < np.array([1e-9]*3+[1e-5]*3+[1e-4])):
            raise ValueError(f"Disagreement on {run.name}, step {j}: {error}")
        tests.append(dict(completed_steps=j, particle_ids=ids.tolist(), max_abs_error=error.tolist()))
    return dict(run_id=run.name, samples=tests)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("runs", type=Path, nargs="+")
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    ref = reference(args.source)
    records = [check(ref, run) for run in args.runs]
    save_json(args.out, dict(authors_sha256=DIGEST, fields=["dx/dt (m/s)"]*3+["dv/dt (m/s^2)"]*3+
                            ["drho/dt (kg/m^3/s)"], runs=records))


if __name__ == "__main__":
    main()
