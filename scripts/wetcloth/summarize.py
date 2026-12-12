"""Check the complete native trajectories. Emit compact, unit-labelled data."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import xml.etree.ElementTree as ET

import numpy as np

if __package__:
    from .reproduce import ARMS, REV, TBB_REV, SCENE_SHA, STEPS, THREADS, XML, digest, scene_for
else:
    from reproduce import ARMS, REV, TBB_REV, SCENE_SHA, STEPS, THREADS, XML, digest, scene_for

FRAME = struct.Struct("<iii")
HEADER = ("dt_s", "dx_cm", "faces", "theta_rad", "solid_fraction", "sigma_dyn_cm",
          "surface_tension", "drag", "solve_solid", "pressure_on_solid", "capture_rate", "threads")
N = 10_000


def read_header(stream, arm):
    fields = stream.readline(1024).split()
    theta = math.radians(40.8) if arm == "wet" else 1.5707963268
    expected = [.0002, .288, 19602, theta, .99, 72, 0, 1, 1, 1, 1, THREADS]
    if fields[:1] != [b"WC1"] or len(fields) != len(expected) + 1:
        raise ValueError("Invalid native header")
    values = np.asarray(fields[1:], dtype=float)
    if not np.allclose(values, expected, rtol=0, atol=1e-14):
        raise ValueError(f"Unexpected native parameters in {arm}")
    return dict(zip(HEADER, values.tolist()))


def frames(stream, steps, n=N):
    for expected in range(steps + 1):
        raw = stream.read(FRAME.size)
        if len(raw) != FRAME.size:
            raise ValueError("Missing frame header")
        step, vertices, particles = FRAME.unpack(raw)
        if step != expected or vertices != n or not 0 <= particles < 1_000_000:
            raise ValueError(f"Bad index or dimensions at step {expected}")
        raw = stream.read(56 * (n + particles))
        if len(raw) != 56 * (n + particles):
            raise ValueError("Truncated particle data")
        data = np.frombuffer(raw, "<f8").reshape(-1, 7)
        if not np.isfinite(data).all() or data[:n, 6].min() < -1e-10 or (data[n:, 6] < 0).any():
            raise ValueError(f"Nonfinite state or negative volume at step {step}")
        yield step, data[:n], data[n:]
    if stream.read(1):
        raise ValueError("Unexpected trailing frame or bytes")


def measure(cloth, liquid, center):
    # libWetCloth uses cm, s, g. The last field is a volume, not a density.
    v = liquid[:, 6]
    free = v.sum()
    held = cloth[:, 6].sum()
    return dict(
        free_particles=len(liquid),
        free_ml=float(free),
        cloth_ul=float(held * 1000),
        total_ml=float(free + held),
        center_down_mm=float(-10 * cloth[center, 1].mean()),
        max_down_mm=float(-10 * cloth[:, 1].min()),
        free_y_mm=float(10 * np.average(liquid[:, 1], weights=v)) if free > 0 else None,
        free_vy_mm_s=float(10 * np.average(liquid[:, 4], weights=v)) if free > 0 else None,
    )


def check_log(log, rows):
    if re.search(r"WARNING|failed|\bnan\b|\binf\b", log, flags=re.IGNORECASE):
        raise ValueError("Native log reports a solver warning, failure or invalid number")
    # The two helper names are reversed in TwoDScene.cpp. Compare by particle set.
    vol = re.findall(r"^Liquid Vol, (.*)$", log, flags=re.MULTILINE)
    if len(vol) != len(rows) - 1:
        raise ValueError("Inconsistent number of native log records")
    for line, row in zip(vol, rows[1:]):
        values = np.asarray(line.split(","), float)
        measured = [row["cloth_ul"] / 1000, row["free_ml"], row["total_ml"]]
        if len(values) != 3 or not np.allclose(values, measured, rtol=6e-6, atol=1e-13):
            raise ValueError("Volume observer disagrees with native log")
    pcr = re.findall(r"\[pcr total iter: (\d+), res: ([^/]+)/([^,]+),", log)
    substeps = [int(n) for n in re.findall(r"# sub-step: \((\d+)\)", log)]
    amg = log.count("[amg pcg total iter:")
    if (len(substeps) != len(vol) or sum(substeps) != len(pcr)
            or amg != (sum(substeps) if rows[0]["free_particles"] else 0)):
        raise ValueError("Incomplete substep, pressure or solid diagnostics")
    return dict(substeps=sum(substeps), solid_pcr_records=len(pcr),
                max_pcr_iterations=max(int(r[0]) for r in pcr),
                pcr_over_printed_relative_target=sum(float(r) > float(c) for _, r, c in pcr),
                max_pcr_relative_residual=max(float(r) for _, r, _ in pcr),
                amg_pcg_records=amg)


def analyze(folder, arm, source, initial, center):
    manifest = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    expected = dict(arm=arm, revision=REV, tbb_revision=TBB_REV, steps=STEPS, threads=THREADS)
    if any(manifest[k] != v for k, v in expected.items()):
        raise ValueError(f"Unexpected run configuration in {arm}")
    for name in ("scene.xml", "trace.bin", "solver.log"):
        if digest(folder / name) != manifest["hashes"][name]:
            raise ValueError(f"Hash mismatch for {arm}/{name}")
    if (folder / "scene.xml").read_bytes() != scene_for(source, arm):
        raise ValueError(f"Unexpected XML differences in {arm}")
    rows, snapshots = [], {}
    with (folder / "trace.bin").open("rb") as f:
        settings = read_header(f, arm)
        min_vertex_ml = 0.0
        for i, cloth, fluid in frames(f, STEPS):
            if (len(fluid) == 0) != (arm == "dry"):
                raise ValueError(f"Unexpected liquid population in {arm} at {i}")
            if i == 0:
                if not np.allclose(cloth[:, :3], initial, rtol=0, atol=1e-13):
                    raise ValueError("Observed initial vertices disagree with XML")
                if np.any(cloth[:, 3:]) or np.any(fluid[:, 3:6]):
                    raise ValueError("Unexpected initial velocity or absorbed liquid")
                manifest["initial_cloth_sha256"] = hashlib.sha256(cloth).hexdigest()
                manifest["initial_fluid_sha256"] = hashlib.sha256(fluid).hexdigest()
            row = dict(arm=arm, step=i, time_ms=i * settings["dt_s"] * 1000,
                       **measure(cloth, fluid, center))
            rows.append(row)
            min_vertex_ml = min(min_vertex_ml, float(cloth[:, 6].min()))
            if i in (0, 480, STEPS):
                snapshots[i] = (cloth, fluid)
    v0 = rows[0]["total_ml"]
    drift = max(abs(r["total_ml"] - v0) for r in rows)
    if (arm != "dry" and v0 <= 0) or drift > max(v0 * 1e-6, 1e-12):
        raise ValueError("Missing fluid or unexpected volume drift")
    log_checks = check_log((folder / "solver.log").read_text(encoding="utf-8"), rows)
    stats = dict(**manifest, settings=settings, diagnostics=log_checks, initial=rows[0],
                 final=rows[-1], max_abs_volume_drift_ml=drift, min_vertex_liquid_ml=min_vertex_ml,
                 max_cloth_ul=max(r["cloth_ul"] for r in rows))
    return stats, rows, snapshots


def compare(stats, curves):
    for key in ("exe_sha256", "tbb_sha256", "initial_cloth_sha256", "initial_fluid_sha256"):
        if len({v[key] for a, v in stats.items() if key != "initial_fluid_sha256" or a != "dry"}) != 1:
            raise ValueError(f"Paired inputs disagree on {key}")
    result = {}
    for arm, ref, metric in [
        ("native", "dry", "center_down_mm"), ("wet", "native", "center_down_mm"),
        ("wet", "native", "cloth_ul"), ("wet", "native", "free_y_mm"),
        ("repeat", "native", "center_down_mm"), ("repeat", "native", "cloth_ul"),
        ("repeat", "native", "free_y_mm"),
    ]:
        delta = np.array([r[metric] - q[metric] for r, q in zip(curves[arm], curves[ref])])
        result[f"{arm}_minus_{ref}_{metric}"] = dict(final=float(delta[-1]),
                                                     max_abs=float(np.max(np.abs(delta))))
    return result


def summarize(runs, out):
    source = (runs / "native/scene.xml").read_bytes()
    initial = np.array([list(map(float, p.get("x").split())) for p in ET.fromstring(source).findall("particle")])
    center = np.flatnonzero(np.linalg.norm(initial[:, [0, 2]], axis=1) < .11)
    if initial.shape != (N, 3) or len(center) != 4:
        raise ValueError("Expected the native 100x100 square cloth grid")
    stats, curves, shots = {}, {}, {}
    for arm in ARMS:
        stats[arm], curves[arm], shots[arm] = analyze(runs / arm, arm, source, initial, center)
    summary = dict(schema="wetcloth_native_v1", scene=XML, xml_lf_sha256=SCENE_SHA,
                   source="https://github.com/raymondyfei/libwetcloth", ir_equivalent=False,
                   paper="https://doi.org/10.1145/3197517.3201392",
                   center_indices=center.tolist(), arms=stats, deltas=compare(stats, curves))
    out.mkdir(parents=True, exist_ok=True)
    with (out / "curves.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(curves["native"][0]))
        writer.writeheader()
        for arm in ARMS:
            writer.writerows(curves[arm])
    (out / "index.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if __package__:
        from .plot import plot
    else:
        from plot import plot
    plot(curves, shots, out / "comparison.png")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    summarize(args.runs, args.out)
