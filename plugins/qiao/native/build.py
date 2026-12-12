"""Build from a CUDA-enabled C++ developer shell into an external directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--arch", default="native")
    cli.add_argument("--nvcc", default="nvcc")
    cli.add_argument("--allow-newer-msvc", action="store_true")
    args = cli.parse_args()
    dest = args.out.resolve()
    dest.mkdir(parents=True, exist_ok=True)
    src = Path(__file__).resolve().with_name("qiao.cu")
    exe = dest/("qiao.exe" if os.name == "nt" else "qiao")
    cmd = [args.nvcc, "-std=c++17", "-arch="+args.arch, "-O3"]
    if args.allow_newer_msvc:
        cmd.extend(["-allow-unsupported-compiler", "-D_ALLOW_COMPILER_AND_STL_VERSION_MISMATCH"])
    cmd.extend([str(src), "-o", exe.name])
    subprocess.run(cmd, cwd=dest, check=True)
    record = dict(sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (exe, src)},
                  compiler=subprocess.check_output([args.nvcc, "--version"], text=True),
                  executable=json.loads(subprocess.check_output([exe, "--version"])), command=cmd)
    (dest/"build.json").write_text(json.dumps(record, indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    main()
