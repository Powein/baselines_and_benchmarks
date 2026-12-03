"""Translate native, reorderable particle ids and emission lifetimes to fixed IR slots."""
import heapq

import numpy as np

from sphbench.io import read_json
from sphbench.trajectory import Frame


def standard_frames(case, arrays, work):
    job = read_json(work/"driver.json")
    length, clock = job["length_m"], job["time_s"]
    nf = case["counts"]["liquid_slots"]
    initial = np.load(work/"initial_slots.npy", allow_pickle=False)
    initial_set = set(initial.tolist())
    pools = [[slot for slot in range(first, first+count) if slot not in initial_set]
             for first, count in job["ir_pools"]]
    current = {}
    slots = np.full(nf, -1, dtype=np.int64)
    paths = sorted((work/"frames").glob("frame_*.npz"))
    if len(paths) != job["outer_steps"]+1:
        raise ValueError("Incomplete SPlisHSPlasH outer frames")
    for i, path in enumerate(paths):
        with np.load(path, allow_pickle=False) as data:
            t = i*job["outer_dt_s"]
            native_t = float(data["native_time"])*clock
            if path.stem != f"frame_{i:06d}" or abs(t-native_t) > 5*np.finfo(np.float32).eps*max(t, 1e-15):
                raise ValueError(f"Missing frame or native clock mismatch at outer step {i}")
            native, serial, source = data["native_id"], data["serial"], data["source"]
            n = len(native)
            x, v = data["x"]*length, data["v"]*(length/clock)
            rho, valid = data["rho"].copy(), data["density_valid"]
            if (any(ids.dtype.kind not in "ui" or ids.shape != (n,) for ids in (native, serial, source))
                    or np.any(native >= nf) or np.any(native < 0) or len(np.unique(native)) != n
                    or len(np.unique(serial)) != n or np.any(serial < 0)
                    or x.shape != (n, 3) or v.shape != x.shape or rho.shape != (n,) or valid.shape != (n,)
                    or not all(np.isfinite(a).all() for a in (x, v, rho)) or np.any(rho < 0)):
                raise ValueError("Invalid native identity or particle fields")
            keep = np.ones(n, bool)
            for drain in case["outflows"]:
                keep &= np.all((x >= drain["min"]) & (x <= drain["max"]), axis=1)
            indices = np.flatnonzero(keep)
            serials = serial[keep].tolist()
            for identity in current.keys() - set(serials):
                slot, owner = current.pop(identity)
                slots[slot] = -1
                if owner >= 0:
                    heapq.heappush(pools[owner], slot)
            born = np.zeros(nf, bool)
            dest = np.empty(len(indices), dtype=int)
            for k, (row, identity) in enumerate(zip(indices, serials)):
                owner = int(source[row])
                if identity not in current:
                    if identity < len(initial) and owner == -1:
                        slot = int(initial[identity])
                    elif identity >= len(initial) and 0 <= owner < len(pools) and pools[owner]:
                        slot = heapq.heappop(pools[owner])
                    else:
                        raise ValueError("Unknown emission source or insufficient IR slots in its pool")
                    current[identity] = (slot, owner)
                    slots[slot] = identity
                    born[slot] = i > 0
                dest[k], old_owner = current[identity]
                if owner != old_owner:
                    raise ValueError("An emission lifetime changed source")
            if i == 0 and (len(dest) != len(initial) or set(dest) != initial_set):
                raise ValueError("Native and bundle initial masks differ")
            positions = np.array(arrays["x_initial"])
            velocities = np.zeros_like(positions)
            density = np.full(nf, np.nan)
            positions[dest], velocities[dest] = x[indices], v[indices]
            # Freshly emitted particles have no DFSPH density sample until the next solve.
            rho[(rho == 0) | ~valid] = np.nan
            density[dest] = rho[indices]
            yield Frame(t, positions, velocities, density, slots >= 0, stage=0, born_fluid=born)
