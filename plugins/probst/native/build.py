"""Build the standalone CPU solver into an out-of-tree directory."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cxx", default="g++")
    args = parser.parse_args()
    src = Path(__file__).resolve().with_name("probst.cpp")
    args.output.mkdir(parents=True, exist_ok=True)
    exe = args.output / ("probst24_free.exe" if os.name == "nt" else "probst24_free")
    flags = ["-std=c++17", "-O3", "-fno-math-errno", "-fopenmp", "-Wall", "-Wextra"]
    if os.name == "nt":
        flags.append("-static")
    compiler = subprocess.check_output([args.cxx, "--version"], text=True).splitlines()[0]
    subprocess.run([args.cxx, *flags, src, "-o", exe], check=True)
    data = dict(compiler=compiler, flags=flags, executable_sha256=digest(exe), source_sha256=digest(src))
    exe.with_suffix(".build.json").write_text(json.dumps(data, indent=2)+"\n", encoding="utf8")
    print(exe.resolve())


if __name__ == "__main__":
    main()
