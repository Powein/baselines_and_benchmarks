"""Standard trajectory v1: standalone little-endian NPY fields, memory-mapped by frame."""
from dataclasses import dataclass
from contextlib import ExitStack
from pathlib import Path
import tempfile

import numpy as np

from .io import read_json, save_json
from .particles import dynamic


@dataclass
class Frame:
    t_s: float
    x: np.ndarray
    v: np.ndarray | None = None
    rho: np.ndarray | None = None
    active_fluid: np.ndarray | None = None
    outer: bool = True
    stage: int = -1
    born_fluid: np.ndarray | None = None
    wall_force_N: np.ndarray | None = None


def _write_fields(folder, count, n, nf, groups, frames, optional):
    shapes = dict(t_s=("<f8", ()), x=("<f8", (n, 3)), outer=("u1", ()), stage=("<i4", ()))
    fields = dict(v=("<f8", (n, 3)), rho=("<f8", (nf,)), active_fluid=("u1", (nf,)), born_fluid=("u1", (nf,)),
                  wall_force_N=("<f8", (groups, 3)))
    shapes.update({k: fields[k] for k in optional})
    with ExitStack() as stack:
        streams = {}
        for key, (dtype, shape) in shapes.items():
            stream = stack.enter_context((folder / (key + ".npy")).open("wb"))
            np.lib.format.write_array_header_2_0(stream, dict(descr=np.dtype(dtype).str, shape=(count, *shape), fortran_order=False))
            streams[key] = stream
        prev, written = -1.0, 0
        for i, frame in enumerate(frames):
            if i >= count or not np.isfinite(frame.t_s) or frame.t_s <= prev or (i == 0 and frame.t_s != 0):
                raise ValueError("Invalid physical frame clock or frame count")
            if i in (0, count-1) and not frame.outer:
                raise ValueError("Expected outer frame at trajectory boundary")
            for key, (dtype, shape) in shapes.items():
                val = getattr(frame, key)
                if val is None or np.shape(val) != shape:
                    raise ValueError(f"Invalid {key} shape at frame {i}")
                if key in ("x", "v") and not np.isfinite(val).all():
                    raise ValueError(f"Nonfinite {key} at frame {i}")
                if key in ("active_fluid", "born_fluid") and not np.isin(val, (0, 1)).all():
                    raise ValueError("Invalid active-fluid mask")
                if key == "rho" and (np.isinf(val).any() or np.any(np.asarray(val) < 0)):
                    raise ValueError("Invalid density")
                if key == "wall_force_N" and np.isinf(val).any():
                    raise ValueError("Invalid wall reaction")
                streams[key].write(np.ascontiguousarray(val, dtype=dtype))
            prev, written = frame.t_s, i + 1
        if written != count:
            raise ValueError("Incomplete standard trajectory")
    return list(shapes)


def write_trajectory(target, case, arrays, count, frames, optional=(), provenance=None):
    target = Path(target)
    nf, n = case["counts"]["liquid_slots"], case["counts"]["nodes"]
    if (dynamic(case) or "active_initial" in arrays) and "active_fluid" not in optional:
        raise ValueError("Dynamic slots require per-frame activity")
    if target.exists() or count < 1:
        raise ValueError("Expected a new trajectory path and a nonempty frame stream")
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        folder = Path(temp) / "trajectory"
        folder.mkdir()
        fields = _write_fields(folder, count, n, nf, len(case["groups"]), frames, optional)
        topology = {"tri": "surface", "tet": "tets", "body_id": "body_id", "surface_material": "surface_material",
                    "mass": "mass", "x_ref": "x_ref", "fixed": "fixed"}
        if "tet10" in arrays:
            topology["tet10"] = "tet10"
        for dest, src in topology.items():
            np.save(folder / (dest + ".npy"), arrays[src], allow_pickle=False)
        info = {k: case[k] for k in ("case_id", "arm_id", "resolution", "groups", "visualization", "stages")}
        info.update(version=1, units="SI", frames=count, nodes=n, nf=nf, dx_m=case["physics"]["diameter"],
                    frame_fields=fields, static_fields=list(topology), provenance=provenance or {})
        save_json(folder / "index.json", info)
        folder.rename(target)
    return target


class Trajectory:
    def __init__(self, path):
        self.path = Path(path)
        self.info = read_json(self.path / "index.json")
        if self.info["version"] != 1 or self.info["units"] != "SI":
            raise ValueError("Unknown standard trajectory version or units")
        self.data = {key: np.load(self.path / (key + ".npy"), mmap_mode="r", allow_pickle=False)
                     for key in self.info["static_fields"] + self.info["frame_fields"]}
        self.t = self.data["t_s"]
        if (len(self.t) != self.info["frames"] or self.t[0] != 0 or not np.isfinite(self.t).all()
                or np.any(np.diff(self.t) <= 0)):
            raise ValueError("Invalid standard physical clock")
        self.nf = self.info["nf"]
        self.outer = np.flatnonzero(self.data["outer"])

    def frame(self, i):
        d = self.data
        return Frame(float(self.t[i]), d["x"][i], d["v"][i] if "v" in d else None,
                     d["rho"][i] if "rho" in d else None,
                     d["active_fluid"][i].astype(bool) if "active_fluid" in d else np.ones(self.nf, bool),
                     bool(d["outer"][i]), int(d["stage"][i]),
                     d["born_fluid"][i].astype(bool) if "born_fluid" in d else None,
                     d["wall_force_N"][i] if "wall_force_N" in d else None)

    def at_time(self, t):
        """Display interpolation only. Birth/death events take effect at their stored endpoints."""
        if not self.t[0] <= t <= self.t[-1]:
            raise ValueError("Display time outside recorded interval")
        j = int(np.searchsorted(self.t, t))
        if abs(self.t[j]-t) <= 1e-14:
            return self.frame(j)
        if j and t-self.t[j-1] <= 1e-14:
            return self.frame(j-1)
        a, b = self.frame(j - 1), self.frame(j)
        weight = (t - a.t_s) / (b.t_s - a.t_s)
        changed_mask = a.active_fluid != b.active_fluid
        if b.born_fluid is not None:
            changed_mask |= b.born_fluid
        changed = np.flatnonzero(changed_mask)
        def interpolate(left, right):
            if left is None or right is None:
                return None
            values = (1-weight)*left + weight*right
            values[changed] = left[changed]
            return values
        return Frame(t, interpolate(a.x,b.x), interpolate(a.v,b.v), interpolate(a.rho,b.rho),
                     active_fluid=a.active_fluid, outer=False, stage=a.stage)
