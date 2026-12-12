"""Repeat the prescribed plate experiment with twice as many explicit substeps."""
import argparse
from pathlib import Path

from sphbench.io import Paths, save_json
from sphbench.ir import build, load_arrays, validate, verify_controls, write_bundle
from sphbench.runner import execute, run_id, RunFailure


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("runs/qdt"))
    cli.add_argument("--arms", nargs="+", default=["angle_30", "angle_60"])
    args = cli.parse_args()
    paths = Paths()
    root = args.out.resolve()/run_id()[-8:]
    print(root, flush=True)
    for level in ["base", "standard"]:
        for arm in args.arms:
            dest = root/"checks"/level/arm
            ref = build(paths, "g1_sessile_drop", arm, level, dest/"baseline")
            m = validate(ref)
            m["arm_id"] += "_half"
            m["external_baselines"] = {"qiao": {"qiao26": {"dt_divisor": 2}}}
            half = write_bundle(dest/"half", m, load_arrays(ref, m))
            check = verify_controls([ref, half], arm, ["external_baselines.qiao.qiao26.dt_divisor"],
                                    ["initial_liquid_sha256", "solids_sha256"])
            save_json(dest/"checks.json", check)
            try:
                print(execute(paths, half, "qiao26", root, preview=False), flush=True)
            except RunFailure as e:
                if (e.phase, e.status) != ("solve", "partial"):
                    raise
                print(e, flush=True)


if __name__ == "__main__":
    main()
