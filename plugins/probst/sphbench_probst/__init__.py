"""Free-fluid subset of Probst & Teschner, TOG 44(1), independent CPU implementation."""
from contextlib import suppress
import json
import os
from pathlib import Path
import subprocess
import time

import numpy as np
import psutil

from sphbench.adapters import SolverAdapter
from sphbench.io import read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps, validate
from sphbench.trajectory import Frame, write_trajectory


def _frames(work, cfg, arrays):
    n, steps, parts = cfg["n"], cfg["steps"], cfg["parts"]
    path = work/"frames.bin"
    if path.stat().st_size != (steps+1)*64*n:
        raise ValueError("Incomplete or extra Probst frame data")
    log = np.genfromtxt(work/"steps.csv", names=True, delimiter=",", ndmin=1)
    if (not np.isfinite(log.view(float)).all()
            or not np.array_equal(log["step"], np.arange(1, steps*parts+1))
            or not np.allclose(log["t_s"], log["step"]*(cfg["dt"]/parts), atol=1e-14, rtol=0)
            or np.max(log["complementarity"]) > cfg["tolP"]
            or np.max(log["force_scaled"]) > cfg["tolST"]
            or np.max(log["compression"]+log["force_N"]) > .001):
        raise ValueError("Missing steps or unconverged residuals")
    with path.open("rb") as f:
        for i in range(steps+1):
            data = np.fromfile(f, dtype="<f8", count=8*n)
            x, v = data[:6*n].reshape(2, n, 3)
            rho, pressure = data[6*n:].reshape(2, n)
            if not np.isfinite(data).all() or np.any(rho <= 0) or np.any(pressure < 0):
                raise ValueError(f"Invalid native state at frame {i}")
            if i == 0:
                if not np.array_equal(x, arrays["x_initial"]) or not np.array_equal(v, arrays["v_initial"]):
                    raise ValueError("Initial condition mismatch")
            elif not np.isclose(pressure.mean(), log["mean_pressure_Pa"][i*parts-1], atol=1e-12, rtol=1e-11):
                raise ValueError("Pressure log mismatch")
            yield Frame(i*cfg["dt"], x, v=v, rho=rho, active_fluid=np.ones(n, bool), stage=0 if i else -1)


class Probst(SolverAdapter):
    solver_id = "probst24_free"

    def __init__(self, paths):
        binary = self.solver_id + (".exe" if os.name == "nt" else "")
        self.exe = paths.path("probst_bin", paths.root.parent/"baselines/probst-build"/binary)
        self.threads = os.environ.get("SPHBENCH_PROBST_THREADS", "6")
        self.substeps = os.environ.get("SPHBENCH_PROBST_SUBSTEPS", "1")

    def capabilities(self):
        return dict(fluid=True, rigid_fixed=False, elastic=False, p2p0=False, wetting=False,
                    prescribed_contact_angle=False, prescribed_supports=False, applied_loads=False,
                    emitter_outflow=False, native_audit=False, continuous_ccd=False,
                    density=True, velocities=True, peak_vram=False)

    def _env(self):
        if not 1 <= int(self.threads) <= 1024:
            raise ValueError("Invalid SPHBENCH_PROBST_THREADS")
        return dict(os.environ, OMP_DYNAMIC="FALSE", OMP_NUM_THREADS=str(int(self.threads)))

    def check_available(self):
        try:
            info = json.loads(subprocess.check_output([self.exe, "--version"], env=self._env(), timeout=15))
            if info["solver"] != self.solver_id or info["version"] != "1":
                raise ValueError("Wrong binary protocol")
            build = read_json(self.exe.with_suffix(".build.json"))
            if build["executable_sha256"] != sha256(self.exe):
                raise ValueError("Executable differs from build record")
            source = Path(__file__).resolve().parents[1]/"native/probst.cpp"
            if source.exists() and build["source_sha256"] != sha256(source):
                raise ValueError("Stale executable, rebuild from current source")
            return dict(info, **build, executable=str(self.exe), adapter_sha256=sha256(__file__),
                        substeps=int(self.substeps))
        except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
            raise RuntimeError(f"Build plugins/probst/native/build.py and set SPHBENCH_PROBST_BIN if needed. "
                               f"{self.exe}: {exc}") from exc

    def prepare_input(self, bundle, work):
        m = validate(bundle)
        a = load_arrays(bundle, m)
        stage, p = m["stages"][0], m["physics"]
        n = m["counts"]["liquid_slots"]
        if (len(m["stages"]) != 1 or stage.get("applied_loads") or stage.get("prescribed_supports")
                or not n or n != m["counts"]["nodes"] or n != m["counts"]["initial_active_liquid"]
                or m["emitters"] or m["outflows"] or np.any(a["fixed"])
                or np.any(np.asarray(p["equilibrium_angles"]) != 90.)):
            raise ValueError("Probst subset requires one free-fluid stage without solids, loads or emitters")
        if not np.allclose(a["mass"], p["rho0"]*p["diameter"]**3, atol=0, rtol=1e-10):
            raise ValueError("Expected uniform particle mass rho0 h^3")
        if m.get("external_baselines", {}).get("probst"):
            raise ValueError("Probst subset accepts SI physics directly, no override profile")
        cfg = dict(n=n, steps=stage_steps(stage), parts=int(self.substeps), limit=500, dt=stage["dt_s"],
                   h=p["diameter"], rho0=p["rho0"], nu=p["nu"], gamma=p["surface_tension"],
                   gravity=p["gravity"], tolP=1.e-4, tolST=.001)
        if not 1 <= cfg["parts"] <= 1024 or not np.isfinite(list(cfg.values())).all():
            raise ValueError("Invalid SI parameters or SPHBENCH_PROBST_SUBSTEPS")
        work.mkdir(parents=True, exist_ok=True)
        np.stack([a["x_initial"], a["v_initial"]]).astype("<f8").tofile(work/"initial.bin")
        (work/"config.txt").write_text(" ".join(map(str, cfg.values()))+"\n", encoding="ascii")
        save_json(work/"parameter_mapping.json", dict(
            hashes=m["hashes"], sphipc_si=p, native=cfg, source="10.1145/3708034",
            kernel="3D cubic spline", pressure_support_h=2, surface_support_h=3, epsilon=.05,
            jacobi_relaxation=.5, viscosity="Weiler 2018 implicit liquid only, CG relative 1e-9",
            pressure="nonnegative linearized volume constraint; no bulk modulus or repulsion",
            material="SI particle spacing h, rho0 h^3 mass, A0 = pi h^2 / 4, gamma in N/m"))

    @staticmethod
    def _last_frame(work, cfg):
        path = work/"frames.bin"
        return path.stat().st_size//(64*cfg["n"])-1 if path.exists() else -1

    def last_accepted_time(self, bundle, work, run_dir):
        if not (work/"parameter_mapping.json").exists():
            return None
        cfg = read_json(work/"parameter_mapping.json")["native"]
        i = self._last_frame(work, cfg)
        return i*cfg["dt"] if i >= 0 else None

    def run(self, bundle, work, run_dir, *, timeout_s=None):
        cfg = read_json(work/"parameter_mapping.json")["native"]
        env = self._env()
        save_json(work/"command.json", dict(argv=[str(self.exe)], OMP_NUM_THREADS=env["OMP_NUM_THREADS"],
                                             OMP_DYNAMIC=env["OMP_DYNAMIC"]))
        start, peak = time.monotonic(), 0
        with (work/"stdout.log").open("wb") as out, (work/"stderr.log").open("wb") as err:
            with psutil.Popen([str(self.exe)], cwd=work, stdout=out, stderr=err, env=env) as proc:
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
                    advanced = max(0, self._last_frame(work, cfg))
                    save_json(run_dir/"cost.json", dict(exit_code=code, wall_time_s=elapsed, outer_frames=advanced,
                              ms_per_outer_frame=1000*elapsed/advanced if advanced else None,
                              peak_ram_mib=peak/2**20 if peak else None, peak_vram_mib=None,
                              ram_method="driver peak working set or sampled RSS"))
        if code:
            raise RuntimeError(f"Probst exited {code}: {(work/'stderr.log').read_text(errors='replace')[-900:]}")

    def export_standard_trajectory(self, bundle, work, run_dir):
        m = validate(bundle)
        a = load_arrays(bundle, m)
        cfg = read_json(work/"parameter_mapping.json")["native"]
        write_trajectory(run_dir/"standard_trajectory", m, a, cfg["steps"]+1, _frames(work, cfg, a),
                         optional=("active_fluid", "v", "rho"),
                         provenance=dict(solver=self.solver_id, particles="fixed input order, FP64 SI",
                                         substeps=cfg["parts"], density="2h cubic summation at endpoints",
                                         pressure="stored in frames.bin only, never reconstructed via EOS"))

