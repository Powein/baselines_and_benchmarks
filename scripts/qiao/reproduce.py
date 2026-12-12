"""Run the prescribed-angle plate study into a fresh directory. Run from the benchmark checkout."""
import argparse
from pathlib import Path
import subprocess
import sys

from sphbench.io import Paths, read_json, save_json
from sphbench.runner import RunFailure, execute, run_id, suite
from sphbench.visuals import compare

from check_equations import reference
from summarize import MAIN, SOLVERS, LEVELS


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("runs/q"))
    cli.add_argument("--source", type=Path, help="Zenodo ContactAngle_on_solid.py for optional equation checks")
    cli.add_argument("--verify-only", action="store_true")
    args = cli.parse_args()
    paths = Paths()
    root = args.out.resolve()/run_id()[-8:]
    print(root, flush=True)
    if args.source:
        reference(args.source)
    case = "g1_sessile_drop"
    spec = read_json(paths.root/"suites"/(case+".json"))
    galleries = []
    for level in LEVELS:
        batch = suite(paths, dict(spec, resolution=level), root, solvers=list(SOLVERS), verify_only=True)
        if not all(read_json(batch/"suite_manifest.json")["preflight"].values()):
            raise RuntimeError(f"Missing preflight in {batch}")
        galleries.append(batch)
    if args.verify_only:
        return
    for batch in galleries:
        matched = []
        for arm in [*MAIN, "angle_30", "angle_140", "no_surface_tension"]:
            for solver in SOLVERS:
                try:
                    run = execute(paths, batch/"bundles"/arm, solver, root/"pairs", preview=False)
                    if arm in MAIN:
                        matched.append(run)
                except RunFailure as exc:
                    if ((arm, solver) != ("angle_30", "qiao26") or
                            (exc.phase, exc.status) != ("solve", "partial")):
                        raise
                    print(exc, flush=True)
        compare(batch, runs=matched)
    scripts = Path(__file__).resolve().parent
    subprocess.run([sys.executable, scripts/"step_control.py", "--out", root/"substeps"], check=True)
    half, = (root/"substeps").iterdir()
    report = root/"report"
    subprocess.run([sys.executable, scripts/"summarize.py", "--gallery", *galleries,
                    "--roots", root/"pairs", half, "--out", report], check=True)
    if args.source:
        runs = sorted(p for d in [root/"pairs", half] for p in d.glob(case+"/*/qiao26/*/*"))
        subprocess.run([sys.executable, scripts/"check_equations.py", args.source, *runs,
                        "--out", report/"equations.json"], check=True)
    save_json(root/"sources.json", dict(comparisons=[p.name for p in galleries], half=half.name))


if __name__ == "__main__":
    main()
