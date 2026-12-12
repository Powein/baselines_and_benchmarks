"""Compile the free-fluid CUDA kernels from one pinned upstream tree without its GUI."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess


REV = "f4397b9c02a9941649c8bde0063f6abd294e82bd"
HERE = Path(__file__).resolve().parent


def generate(repo, out):
    version = subprocess.check_output(["git", "-C", repo, "rev-parse", "HEAD"], text=True).strip()
    if version != REV or subprocess.check_output(["git", "-C", repo, "status", "--porcelain"]):
        raise ValueError(f"Use a clean peridyno checkout of {REV}")
    particle = repo / "src/Dynamics/Cuda/ParticleSystem"
    core = repo / "src/Core"
    # Pinned, inclusive source line ranges. Only omit scene-graph wrappers and
    # overloads for ghost walls. Do not rewrite any kernel or numerical expression.
    solver = (particle / "SIUnifiedFluid/SemiImplicitUnifiedFluidSolver.cu").read_text(encoding="utf8").splitlines(True)
    density = (particle / "Module/SummationDensity.cu").read_text(encoding="utf8").splitlines(True)
    out.mkdir(parents=True, exist_ok=True)
    (out / "fluid.cuh").write_text(
        "// PeriDyno " + REV + ", Apache-2.0. Free-fluid kernels only.\n" +
        "".join(solver[36:178] + solver[261:481] + density[54:84]), encoding="utf8")
    # Match the upstream CUDA/float build. Only framework metadata is unused here.
    header = (core / "Platform.h.in").read_text(encoding="utf8")
    header = header[:header.index("#if defined(PERIDYNO_PATHS_FROM_CONFIG)")]
    for key, value in zip(["", "_MAJOR", "_MINOR", "_PATCH"], ["1.5.0", "1", "5", "0"]):
        header = header.replace("${PERIDYNO_LIBRARY_VERSION" + key + "}", value)
    (out / "Platform.h").write_text(header, encoding="utf8")
    # Kernel.h uses no scene-graph enums. Avoid pulling in Field.h and the GUI.
    (out / "DeclareEnum.h").write_text("#pragma once\n", encoding="ascii")
    (out / "LICENSE").write_bytes((repo / "LICENSE").read_bytes())
    return [out, core, repo / "external/glm-0.9.9.7", particle / "Module"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--nvcc", default="nvcc")
    parser.add_argument("--arch", default="native")
    parser.add_argument("--allow-newer-msvc", action="store_true")
    args = parser.parse_args()
    repo, out = args.repo.resolve(), args.out.resolve()
    includes = generate(repo, out)
    binary = out / ("liu26.exe" if platform.system() == "Windows" else "liu26")
    cmd = [args.nvcc, "-std=c++17", "-arch=" + args.arch, "-O3", "-DNDEBUG", "-DCUDA_BACKEND",
           "-DGLM_ENABLE_EXPERIMENTAL", '-DUPSTREAM_COMMIT=' + REV, "--expt-relaxed-constexpr"]
    if args.allow_newer_msvc:
        cmd += ["-allow-unsupported-compiler", "-D_ALLOW_COMPILER_AND_STL_VERSION_MISMATCH"]
    cmd += ["-I" + str(folder) for folder in includes] + [str(HERE / "driver.cu"), "-o", str(binary)]
    subprocess.run(cmd, cwd=out, check=True)
    files = [Path(__file__), HERE / "driver.cu", out / "fluid.cuh", binary]
    info = dict(commit=REV, command=cmd, compiler=subprocess.check_output([args.nvcc, "--version"], text=True),
                sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (out / "build.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf8")
    subprocess.run([binary, "--version"], check=True)


if __name__ == "__main__":
    main()
