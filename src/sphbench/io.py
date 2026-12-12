import csv
import hashlib
import json
import os
import re
import sysconfig
import tempfile
from pathlib import Path


def read_json(path):
    with Path(path).open(encoding="utf-8") as f:
        return json.load(f)


def save_json(path, data):
    path = Path(path)
    with tempfile.NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as f:
        temp = Path(f.name)
    try:
        temp.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                        encoding="utf-8", newline="\n")
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def sha256(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def fingerprint(data):
    return hashlib.sha256(json.dumps(data, sort_keys=True, allow_nan=False, separators=(",", ":")).encode()).hexdigest()


def csv_rows(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def identifier(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]*", value):
        raise ValueError(f"Invalid identifier: {value!r}")
    return value


class Paths:
    def __init__(self, root=None):
        checkout = Path(__file__).resolve().parents[2]
        source = checkout if (checkout / "cases").is_dir() else Path(sysconfig.get_path("data")) / "share/sphbench"
        self.root = Path(root or os.environ.get("SPHBENCH_ROOT", source)).expanduser().resolve()
        self.local = read_json(self.root / "local_paths.json") if (self.root / "local_paths.json").exists() else {}
        self.assets = self.path("assets_root", self.root / "assets")
        self.runs = self.path("runs_root", self.root / "runs")
        self.solver_root = self.path("solver_root", self.root.parent / "sphandipc")

    def path(self, key, default):
        value = os.environ.get("SPHBENCH_" + key.upper()) or self.local.get(key, default)
        return (self.root / Path(value).expanduser()).resolve()
