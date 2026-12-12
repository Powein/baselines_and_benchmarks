"""Run Fei et al.'s native scene and single-edit controls without converting IR."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT.parent / "baselines"
XML = "assets/general_examples/impermeable_small.xml"
SCENE_SHA = "7776c84d9663b54d6dbae1dd22af2c663ba84e3bfa950a99bddb71994035a8e7"
REV = "b43993d775a0f9e3a9e32611f26936f2528fac37"
TBB_REV = "a00cc3b8b5fb4d8115e9de56bf713157073ed68c"
ARMS = ("native", "wet", "dry", "repeat")
STEPS = 640
THREADS = 12


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_build(exe):
    cache = (exe.parent.parent / "CMakeCache.txt").read_text(encoding="utf-8")
    paths = {line.split(":", 1)[0]: Path(line.split("=", 1)[1]) for line in cache.splitlines()
             if line.startswith(("WETCLOTH_SOURCE:", "TBB_SOURCE:", "CMAKE_HOME_DIRECTORY:"))}
    if paths["CMAKE_HOME_DIRECTORY"].resolve() != Path(__file__).resolve().parent:
        raise ValueError("Expected a build from scripts/wetcloth")
    for name, revision in (("WETCLOTH_SOURCE", REV), ("TBB_SOURCE", TBB_REV)):
        git = ["git", "-C", str(paths[name])]
        head = subprocess.check_output(git + ["rev-parse", "HEAD"], text=True).strip()
        if head != revision or subprocess.check_output(git + ["status", "--porcelain"]):
            raise ValueError(f"Expected a clean {name} checkout at {revision}")
    return paths["WETCLOTH_SOURCE"]


def scene_for(source, arm):
    if hashlib.sha256(source.replace(b"\r\n", b"\n")).hexdigest() != SCENE_SHA:
        raise ValueError("Unexpected upstream scene")
    if arm in ("native", "repeat"):
        return source
    if arm == "wet":
        old = b'<restContactAngle value="1.5707963268"/>'
        new = f'<restContactAngle value="{math.radians(40.8):.17g}"/>'.encode()
    elif arm == "dry":
        old = b'usage="source"'
        new = b'usage="source" sampled="0"'
    else:
        raise ValueError(arm)
    if source.count(old) != 1:
        raise ValueError("Expected exactly one matching XML field")
    return source.replace(old, new)


def run_arm(exe, source, out, arm, steps, threads):
    folder = out / arm
    folder.mkdir(parents=True, exist_ok=False)
    (folder / "scene.xml").write_bytes(scene_for(source, arm))
    command = [str(exe), "scene.xml", str(steps), str(threads), "trace.bin"]
    with (folder / "solver.log").open("wb") as log:
        subprocess.run(command, cwd=folder, check=True, stdout=log, stderr=subprocess.STDOUT)
    manifest = dict(arm=arm, revision=REV, tbb_revision=TBB_REV, steps=steps, threads=threads,
                    exe_sha256=digest(exe), tbb_sha256=digest(exe.with_name("tbb12.dll")),
                    hashes={f: digest(folder / f) for f in ("scene.xml", "trace.bin", "solver.log")})
    (folder / "run.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"{arm} finished ({steps} steps)", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=BASE)
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--arms", nargs="+", choices=ARMS, default=ARMS)
    parser.add_argument("--steps", type=int, default=STEPS)
    parser.add_argument("--threads", type=int, default=THREADS)
    args = parser.parse_args()
    exe = (args.exe or args.base / "wetcloth-build/Release/wetcloth_trace.exe").resolve(strict=True)
    source = (check_build(exe) / XML).read_bytes()
    with ThreadPoolExecutor(max_workers=len(args.arms)) as pool:
        list(pool.map(lambda arm: run_arm(exe, source, args.out, arm, args.steps, args.threads),
                      args.arms))


if __name__ == "__main__":
    main()
