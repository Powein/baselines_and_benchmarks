"""Closed-bridge CPU comparison. From the bench checkout with CMake and Ninja:

    python scripts/wet_contact/lagged_surface.py --build --out runs/lagged/trial

Only the time of evaluating the complete liquid-gas and wetting force changes.
The finest joint run is a temporal reference on the same small mesh.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from sphbench.adapters.native import _stage_input, fluid_clearance
from sphbench.catalog_defaults import scene
from sphbench.cases import construct
from sphbench.io import Paths, read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps, validate, write_bundle
from sphbench.probes_soft_cases import _inner_edge_gap


def build_driver(paths, build):
    root = paths.solver_root
    env = os.environ.copy()
    tools = root / ".tools/w64devkit/bin"
    cmake = "cmake"
    if (tools / "cmake.exe").is_file():
        cmake = tools / "cmake.exe"
        env["PATH"] = str(tools) + os.pathsep + env["PATH"]
    args = [cmake, "-S", Path(__file__).with_name("lagged"), "-B", build, "-G", "Ninja",
            "-DCMAKE_BUILD_TYPE=Release", f"-DSPHIPC_ROOT={root}", f"-DPython3_EXECUTABLE={sys.executable}"]
    if (root / ".tools/CPM").is_dir():
        args.append(f"-DCPM_SOURCE_CACHE={root / '.tools/CPM'}")
    for folder in ("external/libigl-predicates", "build/_deps/predicates-src"):
        if (root / folder / "CMakeLists.txt").is_file():
            args.append(f"-DFETCHCONTENT_SOURCE_DIR_PREDICATES={root / folder}")
            break
    subprocess.run(args, check=True, env=env)
    subprocess.run([cmake, "--build", build, "--parallel", "4", "--target",
                    "lagged_surface", "sphipc_benchmark_cpu"], check=True, env=env)


def bridge(paths, target, duration, dt, tension=.072):
    spec = scene("lagged_bridge", "Liquid cube between two clamped P1 strips", "base",
                 [.0004], dt, duration, [[-.003, -.002, -.002], [.003, .005, .002]],
                 {"bridge": {}}, {})
    spec["physics"].update(equilibrium_angles=[30.], nu=1e-5, surface_tension=tension,
                           max_step_retries=0, newton_tol=1e-6)
    spec["solids"] = [dict(name=name, kind="tet", shape="box", cells=[1, 7, 3],
                           lo=[-.0014, -.0016, -.0012], hi=[-.0006, .004, .0012],
                           rotate_xyz_deg=[0, angle, 0], fixed_above_y_m=.004,
                           density_kg_m3=1000., young_Pa=10000., poisson=.32)
                      for name, angle in (("left", 0), ("right", 180))]
    spec["fluid"] = [dict(name="water", shape="box", bounds=[[-.0006]*3, [.0006]*3])]
    meta, arrays = construct(paths, spec, "bridge", "base")
    if fluid_clearance(meta, arrays) < meta["preflight"]["min_fluid_clearance_m"]:
        raise ValueError("Invalid initial particle clearance")
    return write_bundle(target, meta, arrays)


def tip_gaps(case, arrays, x):
    edges = []
    ref = arrays["x_ref"]
    for name in ("left", "right"):
        body = next(g for g in case["groups"] if g["name"] == name)
        nodes = np.flatnonzero(arrays["body_id"] == body["id"])
        tip = nodes[ref[nodes, 1] == ref[nodes, 1].min()]
        inner = tip[np.isclose(abs(ref[tip, 0]), abs(ref[tip, 0]).min(), rtol=0, atol=1e-14)]
        edges.append(inner[np.argsort(ref[inner, 2])])
    return np.array([_inner_edge_gap(frame[edges[0]], frame[edges[1]]) for frame in x])


def run_arm(build, bundle, job, mode, stage):
    case = validate(bundle)
    arrays = load_arrays(bundle, case)
    _stage_input(bundle, job, case, stage)
    steps, dt = stage_steps(stage), stage["dt_s"]
    print(f"{mode}  {steps} x {dt*1e3:g} ms", flush=True)
    cpu = build / "cpu/sphipc_benchmark_cpu"
    health = subprocess.check_output([cpu, "--contact-health", job / "input", job], text=True)
    initial, = csv.DictReader(health.splitlines())
    if not 0 <= float(initial["free_force_l2_N"]) <= case["preflight"]["max_rest_force_N"]:
        raise ValueError("Initial solid contact exceeds the rest threshold")
    solve = subprocess.run([build / "lagged_surface", mode, job], capture_output=True, text=True)
    audit = subprocess.run([cpu, "--audit-material-geometry", job / "input", job],
                           capture_output=True, text=True)
    save_json(job / "status.json", dict(solve_code=solve.returncode, solve_error=solve.stderr,
                                        audit_code=audit.returncode, audit_error=audit.stderr,
                                        audit_output=audit.stdout))
    if solve.returncode or audit.returncode:
        raise RuntimeError(f"{job}: {solve.stderr} {audit.stderr} {audit.stdout}")
    replay = json.loads(audit.stdout)
    if (replay["accepted_segments"] != steps or replay["completed_frames"] != steps or
            not np.isclose(replay["end_s"], stage["duration_s"], rtol=1e-13, atol=0) or
            any(replay[k] for k in ("fluid_solid_hits", "solid_solid_hits", "tet_segment_failures")) or
            replay["min_segment_det_F"] <= 0):
        raise ValueError("Incomplete or invalid geometry replay")
    log = np.genfromtxt(job / "steps.csv", delimiter=",", names=True, ndmin=1)
    if (len(log) != steps or not all(np.isfinite(log[k]).all() for k in log.dtype.names)
            or not np.allclose(log["time_s"], dt*np.arange(1, steps+1), rtol=1e-13, atol=0)
            or max(log["net_surface_N"]) > 1e-12):
        raise ValueError("Invalid fixed-step clock or surface force")
    if case["physics"]["surface_tension"] and (log["wetting_start_J"][0] >= 0
            or any(log[k][0] <= 0 for k in ("fluid_surface_norm_N", "solid_surface_norm_N"))):
        raise ValueError("Expected an initial wet bridge loading the solids and fluid")
    n = case["counts"]["nodes"]
    x = np.fromfile(job / "accepted_x.f64", "<f8").reshape(steps, n, 3)
    gap = tip_gaps(case, arrays, x)
    active = log["time_s"][log["ss_terms"] > 0]
    row = dict(mode=mode, dt_s=dt, geometry=replay, newton_iterations=int(sum(log["newton"])),
               peak_sf_terms=int(max(log["sf_terms"])), peak_ss_terms=int(max(log["ss_terms"])),
               first_ss_active_s=active[0] if len(active) else None,
               final_tip_gap_m=gap[-1], minimum_tip_gap_m=min(gap),
               max_net_surface_N=max(log["net_surface_N"]),
               signed_surface_work_defect_J=sum(log["surface_work_defect_J"]),
               absolute_surface_work_defect_J=sum(abs(log["surface_work_defect_J"])))
    rhs = np.fromfile(job / "initial_rhs.bin", "<f8").reshape(n, 3)
    return row, x, gap, rhs


def rms_distance(x, ref):
    return np.sqrt(np.mean(np.sum((x-ref)**2, axis=-1)))


def compare(build, bundle, out, strides=(1, 2, 4, 8, 16)):
    case = validate(bundle)
    nf = case["counts"]["liquid_slots"]
    base = case["stages"][0]
    rows = []
    if strides[0] != 1 or any(s < 1 or strides[-1] % s for s in strides):
        raise ValueError("Use nested strides starting at one")
    for stride in strides:
        stage = dict(base, dt_s=base["dt_s"] * stride)
        sample = strides[-1] // stride
        for mode in ("joint", "lagged"):
            job = out / f"{mode}_{stride}"
            row, x, gap, rhs = run_arm(build, bundle, job, mode, stage)
            if mode == "joint":
                if stride == 1:
                    reference, ref_gap = x[-1, :nf], gap[sample-1::sample]
                joint, joint_rhs = x, rhs
            else:
                mismatch = np.linalg.norm(rhs - joint_rhs) / max(np.linalg.norm(joint_rhs), 1e-30)
                if not np.isfinite(mismatch) or mismatch > 1e-8:
                    raise ValueError("Initial wet Newton right-hand sides differ")
                row.update(initial_rhs_relative_difference=mismatch,
                           final_liquid_rms_vs_same_dt_joint_m=rms_distance(x[-1, :nf], joint[-1, :nf]))
            common = gap[sample-1::sample]
            row.update(tip_gap_rms_vs_finest_joint_m=np.sqrt(np.mean((common-ref_gap)**2)),
                       common_tip_gap_m=common.tolist(),
                       final_liquid_rms_vs_finest_joint_m=rms_distance(x[-1, :nf], reference))
            rows.append(row)
    return dict(counts=case["counts"], hashes=case["hashes"], physics=case["physics"],
                solver=read_json(build / "cpu/generated/build_info.json"),
                driver_sha256=sha256(Path(__file__).with_name("lagged") / "main.cpp"),
                script_sha256=sha256(Path(__file__)),
                common_times_s=(np.arange(1, len(ref_gap)+1)*base["dt_s"]*strides[-1]).tolist(),
                duration_s=base["duration_s"], reference_dt_s=base["dt_s"], runs=rows)


if __name__ == "__main__":
    paths = Paths()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", action="store_true")
    parser.add_argument("--build-dir", type=Path, default=paths.solver_root / "build/lagged")
    parser.add_argument("--out", type=Path, required=True, help="New run directory")
    args = parser.parse_args()
    if args.build:
        build_driver(paths, args.build_dir)
    args.out.mkdir(parents=True)
    bundle = bridge(paths, args.out / "case", .0064, .000025)
    summary = compare(args.build_dir, bundle, args.out)
    save_json(args.out / "lagged_surface.json", summary)
