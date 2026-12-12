"""Controlled stiffness / coating scan on the registered two-strip geometry."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from copy import deepcopy
from itertools import product
from pathlib import Path

import numpy as np

from sphbench.io import Paths, save_json
from sphbench.ir import build, load_arrays, validate, verify_controls, write_bundle
from sphbench.runner import execute, run_id


CASE = "g3_elastocapillary_clumping"


def design(paths, root, resolution, stiffness, angles, reference_angles, dt_divisors, window_s):
    """Change exactly the declared IR leaves, retaining the source for provenance."""
    source = build(paths, CASE, "hydrophilic", resolution, root/"source", window_s)
    base = validate(source)
    arrays = load_arrays(source, base)
    bundles, allowed, invariants = {}, {}, {}
    for young in stiffness:
        for angle in angles:
            variants = ["current", "reference"] if angle in reference_angles else ["current"]
            for variant, divisor in product(variants, dt_divisors):
                suffix = {1: "", 2: "_half"}.get(divisor, f"_div{divisor}")
                arm = f"e{young}_a{angle}_{variant}{suffix}"
                m, a = deepcopy(base), dict(arrays)
                m["arm_id"] = arm
                m["physics"].update(equilibrium_angles=[float(angle)],
                                    wetting_reference_area=variant == "reference")
                m["stages"][0]["dt_s"] /= divisor
                a["tet_young"] = np.full_like(arrays["tet_young"], young)
                bundles[arm] = write_bundle(root/"inputs"/arm, m, a)
                fields = []
                if not np.array_equal(arrays["tet_young"], a["tet_young"]):
                    fields.append("input.tet_young.sha256")
                invariants[arm] = ["initial_liquid_sha256"] + ([] if fields else ["solids_sha256"])
                for key in ("equilibrium_angles", "wetting_reference_area"):
                    if base["physics"][key] != m["physics"][key]:
                        fields.append("physics."+key+(".0" if key == "equilibrium_angles" else ""))
                if divisor != 1:
                    fields.append("stages.0.dt_s")
                allowed[arm] = fields
    checks = verify_controls([source, *bundles.values()], base["arm_id"], allowed, invariants)
    if any(sorted(fields) != checks["differences"][arm] for arm, fields in allowed.items()):
        raise ValueError("Control set changed")
    save_json(root/"controls.json", checks)
    return bundles


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--resolution", choices=["base", "standard", "fine"], default="base")
    cli.add_argument("--stiffness", type=int, nargs="+", default=[5000, 10000, 20000, 40000], help="Pa")
    cli.add_argument("--angles", type=int, nargs="+", default=[30, 45, 60, 90, 135])
    cli.add_argument("--reference-angles", type=int, nargs="*", default=[])
    cli.add_argument("--dt-divisors", type=int, nargs="+", default=[1])
    cli.add_argument("--window-s", type=float)
    cli.add_argument("--jobs", type=int, default=1, help="Independent single-thread CPU solves")
    cli.add_argument("--verify-only", action="store_true")
    args = cli.parse_args()
    if not set(args.reference_angles) <= set(args.angles):
        cli.error("Additional controls need a matched current-area arm")
    if min(args.dt_divisors) < 1 or min(args.stiffness) <= 0 or min(args.angles) < 0 or max(args.angles) > 180 or args.jobs < 1:
        cli.error("Positive stiffness and jobs, angles in [0,180] required")
    paths = Paths()
    root = ((args.out or paths.runs/"strip")/run_id()[-8:]).resolve()
    root.mkdir(parents=True)
    print(root, flush=True)
    bundles = design(paths, root, args.resolution, args.stiffness, args.angles,
                     args.reference_angles, args.dt_divisors, args.window_s)
    if args.verify_only:
        return
    done, errors = {}, {}
    with ThreadPoolExecutor(args.jobs) as pool:
        tasks = {pool.submit(execute, paths, b, "sphipc_cpu", root, preview=False): name
                 for name, b in bundles.items()}
        for task in as_completed(tasks):
            name = tasks[task]
            try:
                done[name] = task.result().relative_to(root).as_posix()
            except Exception as exc:
                errors[name] = str(exc)
            print(name, errors.get(name, "completed"), flush=True)
            save_json(root/"batch.json", dict(runs=done, errors=errors))
    if errors:
        raise RuntimeError(f"{len(errors)} failed arms, see {root/'batch.json'}")


if __name__ == "__main__":
    main()
