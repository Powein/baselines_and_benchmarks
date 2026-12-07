"""Replay hash-checked Phase 2R-1 inputs with either measured material and audit the result."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil

from sphbench.adapters.native import Native, _stage_input
from sphbench.io import Paths, fingerprint, read_json, save_json, sha256
from sphbench.ir import load_arrays, validate, write_bundle
from sphbench.metrics import measure

from probe_surface_window import window

ROOT = Path(__file__).resolve().parents[2]
MATERIAL = dict(surface_support_ratio=2.5, surface_smoothing=.05, surface_area_scale=15.058680721279503,
                surface_deficit_deadzone=.05, repulsion_cutoff_ratio=.90)
PHASE2R1 = dict(surface_support_ratio=3., surface_smoothing=.05, surface_area_scale=4.67,
                surface_deficit_deadzone=0., repulsion_cutoff_ratio=.80)


def replay(spec, folder, exe, material=None, trace=False):
    suite, arm, begin, end = spec
    manifest = ROOT/"docs/archive/phase2r1_results"/suite/"comparison_manifest.json"
    entry, = (r for r in read_json(manifest)["runs"] if r["arm"]==arm and r["solver"]=="sphipc_cuda")
    source = (manifest.parent/entry["path"]).resolve()
    case = validate(source/"case_bundle")
    if fingerprint(case) != entry["case_sha256"]:
        raise ValueError(source)
    arrays = load_arrays(source/"case_bundle",case,mmap=False)
    at = window(source,case,begin/1000,end/1000,arrays)
    material = MATERIAL if material is None else material
    case["physics"].update(material)
    cube_probe = case["probes"].get("cube", {})
    if "repulsion_cutoff_ratio" in cube_probe:
        cube_probe["repulsion_cutoff_ratio"] = material["repulsion_cutoff_ratio"]
    out = folder/f"{arm}_{begin:g}_{end:g}"
    out.mkdir()
    native = Native(Paths(),"cpu")
    native.exe = exe
    if trace:
        native.env["SPHIPC_TRIAL_TRACE"] = str(out/"iterations.csv")
    bundle,work = out/"case_bundle",out/"native_raw"
    write_bundle(bundle,case,arrays)
    save_json(out/"run_meta.json",dict(solver=native.solver_id,source=source.name,case_sha=entry["case_sha256"],checkpoint=at.as_posix(),
                                       executable=native.check_available(),material=material,begin_ms=begin,end_ms=end))
    stage = case["stages"][0]
    _stage_input(bundle,work/stage["name"],case,stage)
    save_json(out/"capabilities.json",native.capabilities())
    native.run(bundle,work,out)
    audit = native.run_audit(bundle,work,out)
    save_json(out/"audit.json",audit)
    if not audit["passed"] or not audit["mass_budget_passed"]:
        raise ValueError(f"Native audit failed at {out}")
    native.export_standard_trajectory(bundle,work,out)
    measure(out)
    return out.name


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("exe",type=Path)
    parser.add_argument("--set",choices=("screen","angles","witness","qualification"),default="screen")
    parser.add_argument("--material",choices=("s90","phase2r1"),default="s90")
    parser.add_argument("--trace",action="store_true",help="Request per-Newton diagnostics from an instrumented CPU executable")
    args = parser.parse_args()
    folder = args.folder.resolve()
    folder.mkdir(parents=True,exist_ok=True)
    exe = folder/"solver.exe"
    if not exe.exists():
        shutil.copy2(args.exe,exe)
    elif sha256(args.exe) != sha256(exe):
        raise ValueError("Round executable changed")
    cube, sessile = "g1_cube_to_sphere","g1_sessile_drop"
    if args.set in ("screen","qualification"):
        jobs = [(cube,a,0,36) for a in ("standard","high_gamma")]
        jobs += [(sessile,"angle_30",0,3.2)]
        angle_window = (0,40) if args.set=="qualification" else (32,35.2)
        jobs += [(sessile,f"angle_{a}",*angle_window) for a in (30,60,90,140)]
    elif args.set == "angles":
        jobs = [(sessile,f"angle_{a}",0,40) for a in (30,60,90,140)]
    else:
        jobs = [(cube,"standard",0,.25),(sessile,"angle_30",0,.32),(sessile,"angle_30",32,32.32)]
    with ThreadPoolExecutor(max_workers=len(jobs)) as pool:
        material = MATERIAL if args.material=="s90" else PHASE2R1
        futures = [pool.submit(replay,job,folder,exe,material,args.trace) for job in jobs]
        for future in futures:
            print(future.result(),flush=True)
