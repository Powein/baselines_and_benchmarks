"""Run the two CPS studies, verify shared inputs and archive results in a fresh directory."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

from refine_clock import half_step_bundle
from sphbench.adapters import adapters
from sphbench.io import Paths, read_json, save_json
from sphbench.ir import build, verify_controls
from sphbench.runner import RunFailure, execute, run_id, suite


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("runs/cps"))
    cli.add_argument("--verify-only", action="store_true", help="Check binaries, generate IR and preflight only")
    args = cli.parse_args()
    paths = Paths()
    # The suite and each run already have a timestamp. Leave room for native
    # checkpoint filenames on Windows builds with MAX_PATH still in effect.
    root = args.out.resolve()/run_id()[-8:]
    root.mkdir(parents=True)
    print(root, flush=True)
    binaries = paths.path("cps_repo", paths.root.parent/"baselines/cps-xie23")/"build"

    def backend(gpu):
        name = "sphipc_next" if gpu else "sphipc_next_host"
        os.environ["SPHBENCH_CPS_BIN"] = str(binaries/(name + (".exe" if os.name == "nt" else "")))

    for gpu in [False, True]:
        backend(gpu)
        registered = adapters(paths)
        for name in ("cps_xie23", "sphipc_cuda"):
            registered[name].check_available()

    folder = paths.root/"plugins/cps/suites"
    base = read_json(folder/"cps_bridge.json")
    fine = dict(base, resolution="standard", solvers=["sphipc_cuda", "cps_xie23"])
    dam = read_json(folder/"cps_dam.json")
    specs = [base, fine, dam]
    verified = []
    for spec in specs:
        folder = suite(paths, spec, root/"checks", verify_only=True)
        if not all(read_json(folder/"suite_manifest.json")["preflight"].values()):
            raise RuntimeError(f"Preflight failed in {folder}")
        verified.append(folder/"bundles"/spec["baseline_arm"])
    half = half_step_bundle(paths, root/"clock")
    wet = [build(paths, spec["case_id"], "hydrophilic", spec["resolution"], root/"wet"/spec["resolution"])
           for spec in [base, fine]]
    for i in (0, 1):
        verify_controls([verified[i], wet[i]], base["baseline_arm"], ["physics.surface_tension"],
                        ["solids_sha256", "initial_liquid_sha256"])
    if args.verify_only:
        return

    batches, extra = [], []
    for i, spec in enumerate(specs):
        backend(i == 1)
        batches.append(suite(paths, spec, root, preview=False))
    for name in ["cps_xie23", "cps_xie23_cfl"]:
        try:
            extra.append(execute(paths, verified[2], name, root/"extras", preview=False))
        except RunFailure as exc:
            if (exc.phase, exc.status) != ("solve", "partial"):
                raise
            extra.append(exc.run)
    for name in ["cps_xie23", "cps_joint_control"]:
        extra.append(execute(paths, half, name, root/"extras", preview=False))
    backend(True)
    for bundle, solver in [(verified[2], "cps_xie23_psd"), (verified[0], "cps_xie23"),
                           (half, "cps_xie23"), (half, "sphipc_cuda"), (wet[0], "sphipc_cuda"), (wet[1], "sphipc_cuda")]:
        extra.append(execute(paths, bundle, solver, root/"extras", preview=False))
    save_json(root/"sources.json", {"comparisons": list(map(str, batches)), "extra": list(map(str, extra))})
    subprocess.run([sys.executable, Path(__file__).with_name("summarize.py"), "--comparisons", *batches,
                    "--extra", *extra, "--out", root/"report", "--video-root", root/"wet_bridge"], check=True)


if __name__ == "__main__":
    main()
