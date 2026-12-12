"""Optional pure-fluid interface to PeriDyno's SIUnifiedFluid CUDA kernels."""
from contextlib import suppress
import json
from pathlib import Path
import subprocess
import time

import numpy as np
import psutil

from sphbench.adapters import SolverAdapter
from sphbench.io import read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps, validate
from sphbench.trajectory import Frame, write_trajectory


COMMIT = "f4397b9c02a9941649c8bde0063f6abd294e82bd"


def _native(p, cfg, stage, n):
    required = {"length_m", "time_s", "iterations", "kappa", "lambda", "mu", "gamma",
                "reference_surface_tension_N_m", "reference_nu_m2_s"}
    if not isinstance(cfg, dict) or set(cfg) != required:
        raise ValueError(f"PeriDyno requires exactly {sorted(required)}")
    if any(type(v) not in (int, float) or not np.isfinite(v) or v < 0 for v in cfg.values()):
        raise ValueError("Invalid native material or unit conversion")
    if min(cfg[k] for k in required - {"lambda", "mu", "reference_nu_m2_s"}) <= 0 or type(cfg["iterations"]) != int:
        raise ValueError("Expected positive scales, stiffness, strength and integer iterations")
    # An explicitly declared comparison pair. No implicit linear conversion from N/m.
    if (p["surface_tension"] not in (0, cfg["reference_surface_tension_N_m"])
            or p["nu"] != cfg["reference_nu_m2_s"]):
        raise ValueError("This SI arm has no declared PeriDyno material pairing")
    length, clock = cfg["length_m"], cfg["time_s"]
    return dict(particles=n, steps=stage_steps(stage), iterations=cfg["iterations"],
                dt=stage["dt_s"]/clock, dx=p["diameter"]/length, rho0=p["rho0"],
                gravity_y=p["gravity"]*clock**2/length,
                **{"lambda": cfg["lambda"], "mu": cfg["mu"], "kappa": cfg["kappa"],
                   "gamma": cfg["gamma"] if p["surface_tension"] else 0.})


def _frames(work, n, steps, dt, cfg):
    length, clock = cfg["length_m"], cfg["time_s"]
    path = work / "frames.bin"
    if path.stat().st_size != (steps+1)*n*7*4:
        raise ValueError("Incomplete or extra PeriDyno frame data")
    with path.open("rb") as f:
        for i in range(steps+1):
            data = np.fromfile(f, dtype="<f4", count=7*n).astype(float)
            if not np.isfinite(data).all() or np.any(data[6*n:] <= 0):
                raise ValueError(f"Invalid native state at frame {i}")
            yield Frame(i*dt, data[:3*n].reshape(n, 3)*length,
                        v=data[3*n:6*n].reshape(n, 3)*(length/clock), rho=data[6*n:],
                        active_fluid=np.ones(n, bool), stage=0 if i else -1)


class PeriDyno(SolverAdapter):
    solver_id = "peridyno_liu26"

    def __init__(self, paths):
        self.exe = paths.path("peridyno_bin", "liu26")
        self.profile = paths.path("peridyno_profile", "peridyno_profile.json")

    def capabilities(self):
        return dict(fluid=True, rigid_fixed=False, elastic=False, p2p0=False, wetting=False,
                    prescribed_contact_angle=False, prescribed_supports=False, applied_loads=False,
                    emitter_outflow=False, native_audit=False, continuous_ccd=False,
                    density=True, velocities=True, peak_vram=False)

    def check_available(self):
        try:
            result = subprocess.run([self.exe, "--version"], capture_output=True, text=True, timeout=30)
            if result.returncode:
                raise ValueError(result.stderr.strip())
            info = json.loads(result.stdout)
            if info.get("commit") != COMMIT or info.get("protocol") != 1:
                raise ValueError("Incompatible upstream revision or binary protocol")
            info.update(executable=str(self.exe), executable_sha256=sha256(self.exe),
                        adapter_sha256=sha256(__file__))
            build = self.exe.with_name("build.json")
            if build.is_file():
                record = read_json(build)
                if record["commit"] != COMMIT or record["sha256"][self.exe.name] != info["executable_sha256"]:
                    raise ValueError("Driver differs from build.json")
                info.update(build=record)
            return info
        except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
            raise RuntimeError("Build plugins/peridyno/native/build.py and configure SPHBENCH_PERIDYNO_BIN "
                               f"or peridyno_bin in local_paths.json. {self.exe}: {exc}") from exc

    def prepare_input(self, bundle, work):
        m = validate(bundle)
        a = load_arrays(bundle, m)
        stage, p = m["stages"][0], m["physics"]
        n = m["counts"]["liquid_slots"]
        if (len(m["stages"]) != 1 or stage.get("applied_loads") or stage.get("prescribed_supports")
                or n != m["counts"]["nodes"] or n != m["counts"]["initial_active_liquid"]
                or m["emitters"] or m["outflows"] or np.any(a["fixed"])
                or np.any(np.asarray(p["equilibrium_angles"]) != 90.)):
            raise ValueError("PeriDyno supports one fully active free-fluid stage without walls, coatings or emitters")
        if not np.allclose(a["mass"], p["rho0"]*p["diameter"]**3, atol=0, rtol=1e-10):
            raise ValueError("SIUnifiedFluid requires uniform particle mass rho0*dx^3")
        cfg = m.get("external_baselines", {}).get("peridyno", {}).get(self.solver_id)
        source = "external_baselines.peridyno.peridyno_liu26"
        if cfg is None:
            if not self.profile.is_file():
                raise ValueError(f"Declare {source} or set SPHBENCH_PERIDYNO_PROFILE for a shared IR bundle")
            cfg = read_json(self.profile)
            source = "peridyno_profile"
        native = _native(p, cfg, stage, n)
        work.mkdir(parents=True, exist_ok=True)
        state = np.stack([a["x_initial"]/cfg["length_m"], a["v_initial"]*cfg["time_s"]/cfg["length_m"]])
        state.astype("<f4").tofile(work / "initial.bin")
        (work / "config.txt").write_text(" ".join(map(str, native.values())) + "\n", encoding="ascii")
        save_json(work / "parameter_mapping.json", dict(
            sphipc_si=p, hashes=m["hashes"], outer_dt_s=stage["dt_s"], coefficient_source=source,
            profile=cfg, native=native, kernel="Spiky", support_dx=3, pairwise="Bidirection",
            native_mass_kg=native["rho0"]*(native["dx"]*cfg["length_m"])**3,
            calibration="Uncalibrated comparison. gamma, kappa, lambda and mu are native coefficients.",
            upstream_commit=COMMIT))

    def run(self, bundle, work, run_dir, *, timeout_s=None):
        mapping = read_json(work / "parameter_mapping.json")
        save_json(work / "command.json", dict(argv=[str(self.exe)]))
        start, peak = time.monotonic(), 0
        with (work/"stdout.log").open("wb") as out, (work/"stderr.log").open("wb") as err:
            with psutil.Popen([str(self.exe)], cwd=work, stdout=out, stderr=err) as proc:
                try:
                    while proc.poll() is None:
                        if timeout_s is not None and time.monotonic()-start >= timeout_s:
                            raise TimeoutError(f"{self.solver_id} exceeded {timeout_s:g} s")
                        with suppress(psutil.NoSuchProcess):
                            mem = proc.memory_info()
                            peak = max(peak, getattr(mem, "peak_wset", mem.rss))
                        with suppress(psutil.TimeoutExpired):
                            proc.wait(timeout=.05)
                finally:
                    if proc.poll() is None:
                        with suppress(psutil.NoSuchProcess):
                            proc.kill()
                    code = proc.wait()
                    elapsed = time.monotonic()-start
                    advanced = max(0, self._last_frame(work, mapping))
                    save_json(run_dir/"cost.json", dict(exit_code=code, wall_time_s=elapsed, outer_frames=advanced,
                              ms_per_outer_frame=1000*elapsed/advanced if advanced else None,
                              peak_ram_mib=peak/2**20 if peak else None, peak_vram_mib=None,
                              ram_method="driver peak working set or sampled RSS"))
        if code:
            raise RuntimeError(f"PeriDyno exited {code}: {(work/'stderr.log').read_text(errors='replace')[-900:]}")

    @staticmethod
    def _last_frame(work, mapping):
        path = work / "frames.bin"
        return path.stat().st_size // (7*4*mapping["native"]["particles"])-1 if path.is_file() else -1

    def last_accepted_time(self, bundle, work, run_dir):
        if not (work/"parameter_mapping.json").is_file():
            return None
        mapping = read_json(work / "parameter_mapping.json")
        i = self._last_frame(work, mapping)
        return i*mapping["outer_dt_s"] if i >= 0 else None

    def export_standard_trajectory(self, bundle, work, run_dir):
        m = validate(bundle)
        a = load_arrays(bundle, m)
        mapping = read_json(work / "parameter_mapping.json")
        stage = m["stages"][0]
        n, steps = m["counts"]["liquid_slots"], stage_steps(stage)
        frames = _frames(work, n, steps, stage["dt_s"], mapping["profile"])
        write_trajectory(run_dir/"standard_trajectory", m, a, steps+1, frames,
                         optional=("active_fluid", "v", "rho"),
                         provenance=dict(solver=self.solver_id, upstream=COMMIT, particles="fixed input order",
                                         clock="one FP32 CUDA step per SI outer frame",
                                         density="Spiky summation at endpoints, not an SI pressure law"))
