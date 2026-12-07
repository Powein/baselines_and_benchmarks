"""Replay a Group 1 window from a Phase 2R-1 outer boundary, with native audits."""
import argparse
from pathlib import Path

import numpy as np

from sphbench.adapters.native import Native, _stage_input
from sphbench.drop_physics import _kernel
from sphbench.io import Paths, read_json, save_json, sha256
from sphbench.ir import load_arrays, validate, write_bundle
from sphbench.metrics import measure


def planar_deficit_energy(support, epsilon):
    n = int(np.ceil(support))
    grid = np.indices((2*n+1,)*3)-n
    kernel = _kernel(np.linalg.norm(grid, axis=0), support)
    missing = np.array([kernel[grid[1] > layer].sum()/kernel.sum() for layer in range(n)])
    return np.sum(missing**2 / (np.hypot(missing, epsilon) + epsilon))


def window(run, case, begin, end, arrays):
    stages, offset, first = [], 0., None
    for stage in case["stages"]:
        duration, dt = stage["duration_s"], stage["dt_s"]
        lo, hi = max(0., begin-offset), min(duration, end-offset)
        offset += duration
        if hi-lo < 1e-12:
            continue
        if any(abs(t/dt-round(t/dt)) > 1e-8 for t in (lo, hi)):
            raise ValueError("Window boundaries must be archived outer frames")
        if stage.get("applied_loads") or any(s["kind"] != "translate" for s in stage.get("prescribed_supports", [])):
            raise ValueError("This replay supports constant translations and gravity")
        if first is None:
            src = run / "native_raw" / stage["name"]
            first, = (p for p in (src/"checkpoints").glob("state_*")
                      if abs(read_json(p/"state.json")["time_s"]-lo) < 1e-12)
            for key in ("x", "v"):
                arrays[key+"_initial"] = np.fromfile(first/(key+".bin"), "<f8").reshape(-1, 3)
        stages.append(dict(stage, duration_s=round((hi-lo)/dt)*dt))
    if not stages or not np.isclose(sum(s["duration_s"] for s in stages), end-begin, atol=1e-12, rtol=0):
        raise ValueError("Window extends beyond the archived run")
    case["stages"] = stages
    return first.relative_to(run)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="archived arm run with case_bundle and native_raw")
    parser.add_argument("out", type=Path, help="new output directory")
    parser.add_argument("variant", choices=["before", "cpu_control", "cutoff", "short"])
    parser.add_argument("begin_ms", type=float)
    parser.add_argument("end_ms", type=float)
    parser.add_argument("--cpu-probe", type=Path, help="CPU-only adapter built with repulsion cutoff = dx")
    parser.add_argument("--prepare-only", action="store_true", help="write the window inputs for an external profiler")
    args = parser.parse_args()
    source, out = args.source.resolve(), args.out.resolve()
    case = validate(source/"case_bundle")
    if not 0 <= args.begin_ms < args.end_ms or case["emitters"] or case["outflows"]:
        parser.error("Expected a positive closed-particle window")
    arrays = load_arrays(source/"case_bundle", case, mmap=False)
    checkpoint = window(source, case, args.begin_ms/1000, args.end_ms/1000, arrays)
    candidate = args.variant in ("cutoff", "short")
    if candidate != (args.cpu_probe is not None):
        parser.error("Use --cpu-probe only for the cutoff and short candidates")
    native = Native(Paths(), "cuda" if args.variant == "before" else "cpu")
    if candidate:
        native.exe = args.cpu_probe.resolve(strict=True)
    phy = case["physics"]
    if args.variant == "short":
        old = planar_deficit_energy(phy["surface_support_ratio"], phy["surface_smoothing"])
        phy["surface_support_ratio"] = 2.5
        phy["surface_area_scale"] *= old/planar_deficit_energy(2.5, phy["surface_smoothing"])
    if "cube" in case["probes"]:
        case["probes"]["cube"]["repulsion_cutoff_ratio"] = 1. if candidate else .8
    if "capillary" in case["probes"]:
        # Preserve the official reservoir column grid even on a late restart.
        x0 = np.load(source/"standard_trajectory/x.npy", mmap_mode="r")[0, :case["counts"]["liquid_slots"]]
        case["probes"]["capillary"]["grid_lo"] = (x0[:, [0,2]].min(axis=0)-.5*phy["diameter"]).tolist()
    out.mkdir(parents=True, exist_ok=False)
    bundle, work = out/"case_bundle", out/"native_raw"
    write_bundle(bundle, case, arrays)
    save_json(out/"run_meta.json", dict(solver=native.solver_id, variant=args.variant,
              source=source.name, checkpoint=checkpoint.as_posix(), begin_ms=args.begin_ms, end_ms=args.end_ms,
              source_case_sha256=sha256(source/"case_bundle/case.json"), executable=native.check_available()))
    save_json(out/"capabilities.json", native.capabilities())
    first = case["stages"][0]
    _stage_input(bundle, work/first["name"], case, first)
    if not args.prepare_only:
        native.run(bundle, work, out)
        audit = native.run_audit(bundle, work, out)
        save_json(out/"audit.json", audit)
        if not audit["passed"]:
            raise ValueError(f"Native geometry or mass audit failed in {out}")
        native.export_standard_trajectory(bundle, work, out)
        measure(out)


if __name__ == "__main__":
    main()
