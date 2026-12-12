"""Replay the frozen InterfacePlate sweep with clean and trace-enabled CPS hosts.

Run from the bench root with --archive <cps-motion-20261119-a> --trace <new exe>.
The archive supplies the clean executable, scene and original adapter inputs.
The instrumented host reads the same physics.ini bytes under the name cps.ini.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np


INPUT = "aafebf25cb2e813213ad064bd29a88b00cace12e64a862e46416021ff3a14aba"
CLEAN = "246dd26458b8dd0cc759f053f656eab586711a6fcd4f6d0905cc94a5fe15ca91"
FLAGS = {"SPHIPC_CCD_MODE": "bounded", "SPHIPC_INTERFACE": "0"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def digest(obj):
    data = json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def replay(args):
    archive = args.archive.resolve()
    asset = archive / "interface-load" / ("sweep-" + INPUT[:12])
    scene = read(asset / "scene.json")
    require(scene.pop("input_hash") == digest(scene) == INPUT, "wrong scene")
    for spec in scene["arrays"].values():
        require(sha(asset / spec["file"]) == spec["sha256"], spec["file"])
    source = archive / "verify-load-sweep"
    result = read(source / "result.json")
    require(result["input_hash"] == INPUT, "wrong adapter input")
    recipe = source / result["run"]
    old = archive / "verified-bin/sphipc_next_host.exe"
    require(sha(old) == CLEAN, "unexpected clean executable")
    env = {k: v for k, v in os.environ.items() if not k.startswith("SPHIPC_")} | FLAGS
    builds = {}
    args.out.mkdir(parents=True, exist_ok=False)
    for label, exe, ini in (("clean", old, "physics.ini"), ("trace", args.trace.resolve(), "cps.ini")):
        folder = args.out / label
        folder.mkdir()
        build = json.loads(subprocess.check_output([exe, "--version"], env=env))
        if label == "clean":
            require(build["source_state"] == "clean", "reference is dirty")
        else:
            require(build | {"source_state": "clean"} == builds["clean"]["version"], "incompatible build")
        builds[label] = {"version": build, "sha256": sha(exe)}
        for name in ("adapter.txt", "marker_ids.txt"):
            shutil.copyfile(recipe / name, folder / name)
        shutil.copyfile(recipe / "physics.ini", folder / ini)
        with (folder / "stdout.log").open("wb") as log, (folder / "stderr.log").open("wb") as err:
            subprocess.run([exe, asset, folder], env=env, stdout=log, stderr=err, check=True, timeout=120)
    inputs = ("adapter.txt", "marker_ids.txt", "physics.ini")
    return asset, scene, {
        "builds": builds, "environment": FLAGS, "case": "InterfacePlate/sweep",
        "input_hash": INPUT, "recipe_sha256": {p: sha(recipe / p) for p in inputs},
    }


def rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return [{k: v for k, v in row.items() if not k.endswith("_ms")} for row in csv.DictReader(f)]


def verify(folder, asset, scene, report):
    a, b = folder / "clean", folder / "trace"
    count, dt = scene["schedule"]["step_count"], scene["physics"]["dt"]
    n, nf = scene["arrays"]["x_initial"]["shape"][0], scene["nf"]
    for name, expected in report["recipe_sha256"].items():
        new_name = "cps.ini" if name == "physics.ini" else name
        require(sha(a / name) == sha(b / new_name) == expected, f"{name} mismatch")
    tables = {p.name for p in a.glob("*.csv")} - {"timing.csv"}
    require({"steps.csv", "quality.csv", "markers.csv", "body_observations.csv",
             "linear_solves.csv"} <= tables, "missing reference metrics")
    metrics = {}
    for name in sorted(tables):
        records = rows(a / name)
        require(records == rows(b / name), f"non-timing values changed in {name}")
        metrics[name] = {"rows": len(records), "sha256": digest(records)}
    steps = rows(a / "steps.csv")
    ends = rows(b / "accepted_trace.csv")
    frames = rows(b / "outer_frames.csv")
    require(len(steps) == len(ends) == len(frames) == len(rows(a / "quality.csv")) == count, "incomplete run")
    for i, (step, end, frame) in enumerate(zip(steps, ends, frames), 1):
        require(step["accepted"] == "1" and int(step["step_id"]) == i-1 and
                int(end["step"]) == int(frame["segment"]) == int(frame["frame"]) == i and
                end["time_s"] == frame["time_s"] == step["time_end_s"] and
                float(frame["dt_s"]) == float(step["actual_dt_s"]) == dt and
                end["pairs"] == step["sf_active_terms"], f"inconsistent step {i}")
    activity = {k: sum(int(r[k]) > 0 for r in steps) for k in ("proxy_terms", "sf_movable_terms")}
    require(min(activity.values()) > 0, "no proxy or moving contact")

    x = np.fromfile(b / "accepted_x.f64", "<f8").reshape(count, n, 3)
    rho = np.fromfile(b / "accepted_rho.f64", "<f8").reshape(count, nf)
    require(np.isfinite(x).all() and np.isfinite(rho).all() and (rho > 0).all(), "invalid trajectory")
    x0 = np.fromfile(asset / "x_initial.bin", "<f8").reshape(n, 3)
    checkpoints = [i * count // 10 for i in range(11)]
    hashes = {}
    for key in ("checkpoints", "final_state"):
        ids = checkpoints if key == "checkpoints" else [count]
        for root in (a, b):
            require(sorted(read(p / "state.json")["step"] for p in (root / key).iterdir()) == ids, key)
        for i in ids:
            path = Path(key) / f"state_{i}"
            for file in ("x.bin", "v.bin", "state.json"):
                require(sha(a / path / file) == sha(b / path / file), f"{path}/{file} differs")
            hashes[path.as_posix()] = [sha(a / path / p) for p in ("x.bin", "v.bin")]
            if i:
                v = (x[i-1] - (x0 if i == 1 else x[i-2])) / dt
                require((a / path / "x.bin").read_bytes() == x[i-1].tobytes(), f"x at {i}")
                require((a / path / "v.bin").read_bytes() == v.tobytes(), f"v at {i}")

    # Independently recover endpoint densities via the 3D cubic spline, including self.
    mass = np.fromfile(asset / "mass.bin", "<f8", count=nf)
    ledger = read(b / "fluid_mass.json")
    require(ledger["initial_kg"] == ledger["final_kg"] and ledger["max_particle_change_kg"] == 0
            and abs(ledger["initial_kg"] - mass.sum()) < 1e-14, "fluid mass mismatch")
    radius = 2 * scene["physics"]["diameter"]
    delta = x[:, :nf, None, :] - x[:, None, :nf, :]
    q = np.linalg.norm(delta, axis=-1) / radius
    weights = np.where(q < .5, 1 + 6*q**2*(q-1), 2*np.maximum(1-q, 0)**3)
    error = float(np.abs((8 / (np.pi*radius**3)) * (weights @ mass) - rho).max())
    require(error <= 1e-9, "density trace mismatch")
    report.update(steps=count, duration_s=scene["schedule"]["duration_s"], liquid_particles=nf,
                  tet_count=scene["arrays"]["tets"]["shape"][0], active_steps=activity,
                  non_timing_values_identical=True, common_table_digests=metrics,
                  checkpoint_steps=checkpoints, checkpoint_x_v_byte_identical=True,
                  checkpoint_x_v_sha256=digest(hashes), trace_x_v_match_at_saved_steps=True,
                  accepted_x_sha256=sha(b / "accepted_x.f64"), accepted_rho_sha256=sha(b / "accepted_rho.f64"),
                  fluid_mass=ledger, density_samples=rho.size, density_max_abs_error_kg_m3=error)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=Path("runs/cps_check_plate"))
    parser.add_argument("--report", type=Path, help="JSON destination, defaults to <out>/result.json")
    args = parser.parse_args()
    if args.report is None:
        args.report = args.out / "result.json"
    report = verify(args.out, *replay(args))
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(args.report)


if __name__ == "__main__":
    main()
