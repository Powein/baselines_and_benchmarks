"""Rebuild one timed native input and check every file against inputs.json."""
import argparse
import hashlib
import json
import re
import shutil
import tempfile
from pathlib import Path

import numpy as np


def write_control(path, value):
    # The measured Windows runs used CRLF for the two truncated control files.
    path.write_bytes(value.replace("\n", "\r\n").encode("ascii"))


def prepare_stage(bench, entry, job):
    source = bench / entry["source"]
    (job / "input").mkdir(parents=True)
    for name in entry["files"]:
        file = source / name
        if entry["checkpoint"] is not None and name in ("input/x_initial.bin", "input/v_initial.bin"):
            file = source / "checkpoints" / f"state_{entry['checkpoint']}" / (file.name[0] + ".bin")
        shutil.copyfile(file, job / name)
    adapter = (job / "adapter.txt").read_text().split()
    adapter[4] = str(entry["frames"])
    write_control(job / "adapter.txt", " ".join(adapter) + "\n")
    physics = (job / "physics.ini").read_text()
    write_control(job / "physics.ini", re.sub(r"(?m)^steps=\d+", f"steps={entry['frames']}", physics))


def repeat_fine_stage(source, job):
    shutil.copytree(source, job)
    adapter = (job / "adapter.txt").read_text().split()
    n, nf, nt, ns = map(int, adapter[:4])
    shifts = np.array([[0, 0, 0], [.0625, 0, 0], [0, 0, .0625], [.0625, 0, .0625]])
    count = len(shifts)
    adapter[:4] = [str(value * count) for value in (n, nf, nt, ns)]
    write_control(job / "adapter.txt", " ".join(adapter) + "\n")
    supports = []
    laws = (source / "prescribed_supports.txt").read_text().splitlines()
    for i, delta in enumerate(shifts):
        for law in laws:
            row = law.split()
            row[1] = str(int(row[1]) + (count - 1) * nf + i * (n - nf))
            row[6:9] = map(str, np.array(row[6:9], float) + delta)
            supports.append(" ".join(row))
    write_control(job / "prescribed_supports.txt", "\n".join(supports) + "\n")

    for file in (source / "input").iterdir():
        name = file.stem
        dtype = {"fixed": "u1", "tets": "<i8", "surface": "<i8",
                 "surface_material": "<i8", "body_id": "<i8"}.get(name, "<f8")
        original = np.fromfile(file, dtype)
        if name in ("surface", "tets"):
            values = np.concatenate([original + (count - 1) * nf + i * (n - nf) for i in range(count)])
        elif name.startswith("tet_") or name == "surface_material":
            values = np.tile(original, count)
        else:
            nodes = original.reshape(n, -1)
            copies = []
            for i, delta in enumerate(shifts):
                array = nodes.copy()
                if name in ("x_ref", "x_initial"):
                    array += delta
                if name == "body_id":
                    array += i * (nodes.max() + 1)
                copies.append(array)
            values = np.concatenate([a[:nf] for a in copies] + [a[nf:] for a in copies])
        values.tofile(job / "input" / file.name)


def main():
    directory = Path(__file__).resolve().parent
    manifest = json.loads((directory / "inputs.json").read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("window", choices=manifest)
    parser.add_argument("output", type=Path, help="New native job directory")
    args = parser.parse_args()
    target = args.output.resolve()
    if target.exists():
        parser.error(f"Output already exists: {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        job = Path(tmp) / "job"
        entry = manifest[args.window]
        if args.window == "scaling":
            seed = Path(tmp) / "fine"
            prepare_stage(directory.parents[1], manifest["fine"], seed)
            repeat_fine_stage(seed, job)
        else:
            prepare_stage(directory.parents[1], entry, job)
        for name, expected in entry["files"].items():
            if hashlib.sha256((job / name).read_bytes()).hexdigest() != expected:
                raise ValueError(f"Input SHA-256 mismatch for {name}")
        job.rename(target)
    print(target)


if __name__ == "__main__":
    main()
