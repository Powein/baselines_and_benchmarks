"""Run the base bridge on the standard outer clock, keeping the base mesh and all material arrays."""
import argparse
from pathlib import Path

from sphbench.io import Paths, save_json
from sphbench.ir import build, load_arrays, validate, verify_controls, write_bundle
from sphbench.runner import execute, run_id


def half_step_bundle(paths, root):
    case, arm = "g3_elastocapillary_clumping", "no_surface_tension"
    reference = build(paths, case, arm, "base", root/"base")
    standard = build(paths, case, arm, "standard", root/"standard")
    m = validate(reference)
    m["arm_id"] = "half_dt"
    m["stages"][0]["dt_s"] = validate(standard)["stages"][0]["dt_s"]
    half = write_bundle(root/"half_dt", m, load_arrays(reference, m))
    check = verify_controls([reference, half], arm, ["stages.0.dt_s"],
                            ["solids_sha256", "initial_liquid_sha256"])
    save_json(root/"controls.json", check)
    return half


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("runs/cps_clock"))
    args = cli.parse_args()
    paths = Paths()
    root = args.out.resolve()/run_id()
    half = half_step_bundle(paths, root)
    print(root, flush=True)
    for solver in ("cps_xie23", "sphipc_cuda"):
        print(execute(paths, half, solver, root, preview=False), flush=True)


if __name__ == "__main__":
    main()
