from contextlib import suppress
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np
import psutil

from sphbench.adapters import SolverAdapter
from sphbench.adapters.native import Native
from sphbench.io import read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps, validate
from sphbench.trajectory import Frame, Trajectory, write_trajectory

WORKER = Path(__file__).with_name("worker.py")


def sticky_balls(probe, frame, options):
    """Reuse the registered release criterion but leave liquid-only quantities unavailable."""
    from sphbench.probes_group3 import ball_collision
    if probe.tr.nf:
        raise ValueError("sticky_balls requires a dry trajectory")
    return dict(ball_collision(probe, frame, options), bridge_mass_kg=None, film_bridge=None)


def material_barrier(a, p):
    """Match the material model's activation distance and pressure at half that gap."""
    if p.get("solid_contact_model") != "material":
        raise ValueError("sticky_ipc requires the material contact model")
    triangles = a["x_ref"][a["surface"]]
    edges = triangles - np.roll(triangles, 1, axis=1)
    area2 = np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1)
    height = area2 / np.linalg.norm(edges, axis=2).max(axis=1)
    active = ~a["fixed"][a["tets"]].all(axis=1)
    shear = a["tet_young"]/(2*(1+a["tet_poisson"]))
    pressure = float(shear[active].min())
    # IPC Toolkit evaluates -(s²-1)² log(s²) in the dimensionless distance s=d/h.
    # Its negative derivative at s=1/2 is 9/4 + 3/2 log(4). Legacy kappa is in J/m^4.
    return dict(dhat=min(p["dhat"], float(height.min())/2), half_gap_pressure_Pa=pressure,
                barrier_stiffness_Pa=pressure/(2.25+1.5*np.log(4.)))


def frames(work, stage, arrays):
    dt, count = stage["dt_s"], stage_steps(stage)+1
    paths = sorted((work/"frames").glob("frame_*.npz"))
    if len(paths) < count:
        raise ValueError("Missing or extra IPC Toolkit steps")
    previous, last, boundary = None, -1., 0
    for i, path in enumerate(paths):
        with np.load(path) as raw:
            x, v, t, outer = raw["x"], raw["v"], float(raw["t_s"]), bool(raw["outer"])
        if (path.name != f"frame_{i:08d}.npz" or t <= last or boundary >= count
                or (t != boundary*dt if outer else t >= boundary*dt)):
            raise ValueError("Invalid IPC Toolkit clock")
        if not i:
            if not np.array_equal(x, arrays["x_initial"]) or not np.array_equal(v, arrays["v_initial"]):
                raise ValueError("Initial solid node order or state changed")
        elif not np.allclose(v, (x-previous)/(t-last), rtol=1e-12, atol=1e-12):
            raise ValueError("Inconsistent backward Euler velocity")
        yield Frame(t, x, v, outer=outer, stage=0 if i else -1)
        previous, last = x, t
        boundary += int(outer)
    if boundary != count:
        raise ValueError("Incomplete IPC Toolkit outer clock")


class StickyIPC(SolverAdapter):
    solver_id = "sticky_ipc"

    def __init__(self, paths):
        self.python = paths.path("sticky_python", sys.executable)
        self.replay = Native(paths, "cpu")

    def capabilities(self):
        return dict(fluid=False, rigid_fixed=False, elastic=True, p2p0=False, wetting=False,
                    prescribed_contact_angle=False, prescribed_supports=False, applied_loads=False,
                    emitter_outflow=False, native_audit=False, continuous_ccd=self.replay.exe.is_file(),
                    density=False, velocities=True, peak_vram=False, normal_adhesion=True,
                    tangential_adhesion=False)

    def check_available(self):
        try:
            proc = subprocess.run([self.python, "-I", WORKER, "--version"], capture_output=True, text=True, timeout=30)
            if proc.returncode:
                raise RuntimeError((proc.stderr or proc.stdout).strip())
            info = json.loads(proc.stdout)
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
            raise RuntimeError("Configure SPHBENCH_STICKY_PYTHON or sticky_python in local_paths.json "
                               f"with Python containing ipctk==1.6.1, numpy and scipy. {self.python}: {exc}") from exc
        return dict(info, python=str(self.python), executable_sha256=sha256(info["executable"]),
                    worker_sha256=sha256(WORKER), python_sha256=sha256(self.python))

    def prepare_input(self, bundle, work):
        m = validate(bundle)
        stage, p = m["stages"][0], m["physics"]
        a = load_arrays(bundle, m)
        if (len(m["stages"]) != 1 or stage.get("applied_loads") or stage.get("prescribed_supports")
                or not len(a["tets"]) or any(g["kind"] != "tet" for g in m["groups"])
                or m["emitters"] or m["outflows"] or p.get("friction") or p.get("adaptive_cfl")
                or a["fixed"].all() or a["v_initial"][a["fixed"].astype(bool)].any()):
            raise ValueError("sticky_ipc requires one dry P1 stage, stationary supports and no friction or loads")
        opts = m.get("external_baselines", {}).get("ipctk", {}).get(self.solver_id)
        required = {"eps_c", "dhat_p", "dhat_a"}
        if (not isinstance(opts, dict) or not required.issubset(opts)
                or set(opts)-required-{"newton_tol", "adhesion_set", "between_bodies"}):
            raise ValueError("Declare external_baselines.ipctk.sticky_ipc with eps_c, dhat_p and dhat_a")
        if (not all(type(opts[k]) in (int, float) and np.isfinite(opts[k]) for k in required)
                or not 0 < opts["dhat_p"] < opts["dhat_a"] or opts["eps_c"] < 0):
            raise ValueError("Require eps_c >= 0 and 0 < dhat_p < dhat_a in metres")
        params = {k: p[k] for k in ("gravity", "threads", "ccd_tol", "max_newton", "newton_tol")}
        if (opts.get("adhesion_set", "improved") not in ("improved", "ipc")
                or type(opts.get("between_bodies", False)) is not bool
                or type(opts.get("newton_tol", params["newton_tol"])) not in (float, int)):
            raise ValueError("Invalid normal adhesion set, body filter or Newton tolerance")
        params["newton_tol"] = opts.get("newton_tol", params["newton_tol"])
        params.update(material_barrier(a, p))
        if (not np.isfinite(list(params.values())).all() or
                any(val <= 0 for key, val in params.items() if key != "gravity")
                or any(type(params[key]) is not int for key in ("threads", "max_newton"))):
            raise ValueError("Invalid barrier or stepping parameters")
        retries = p.get("max_step_retries", 8)
        if type(retries) is not int or retries < 0:
            raise ValueError("Invalid bisection budget")
        driver = dict(params, **opts, Y=float(a["tet_young"].min()), dt_s=stage["dt_s"],
                      steps=stage_steps(stage), max_step_retries=retries)
        work.mkdir(parents=True, exist_ok=True)
        np.savez(work/"initial.npz", **a)
        save_json(work/"driver.json", driver)
        save_json(work/"parameter_mapping.json", dict(
            solids_sha256=m["hashes"]["solids_sha256"], solver=self.solver_id, sphipc_si=p, driver=driver,
            backend="ipctk normal adhesion, area weighting, IMPROVED_MAX_APPROX physical barrier",
            adhesion_set=driver.get("adhesion_set", "improved"), between_bodies=driver.get("between_bodies", False),
            linear="Jacobi CG with residual check and sparse LU fallback for >= 1000 free DOFs, direct otherwise",
            barrier="dhat capped by half the minimum rest altitude, pressure at dhat/2 = min active G, legacy kappa unused",
            solids="IR P1 node order, lumped masses, tet_young/poisson/density, compressible log-J Neo-Hookean",
            adhesion="Y = minimum tet Young modulus (Pa), eps_c = dimensionless, tangential coefficient 0",
            newton="infinity norm of nodal correction divided by dt (m/s), backward Euler, outer interval bisection",
            ignored="dry arm has no liquid, surface tension or coating response"))
        if self.replay.exe.is_file():
            native = self.replay.prepare_input(bundle, work/"preflight")["native"]
            if not np.allclose([driver["dhat"], driver["half_gap_pressure_Pa"]],
                               [float(native["solid_dhat_m"]), float(native["half_gap_pressure_Pa"])],
                               rtol=1e-11, atol=0):
                raise ValueError("Different solid barrier distances or half-gap pressures")

    def run(self, bundle, work, run_dir, *, timeout_s=None):
        argv = [str(self.python), "-I", "-u", str(WORKER)]
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        save_json(work/"command.json", dict(argv=argv, blas_threads=1))
        start, peak = time.monotonic(), 0
        with (work/"stdout.log").open("wb") as out, (work/"stderr.log").open("wb") as err:
            with psutil.Popen(argv, cwd=work, env=env, stdout=out, stderr=err) as proc:
                try:
                    while proc.poll() is None:
                        if timeout_s is not None and time.monotonic()-start >= timeout_s:
                            raise TimeoutError(f"sticky_ipc reached its {timeout_s:g} s solve budget")
                        with suppress(psutil.NoSuchProcess, psutil.TimeoutExpired):
                            for child in [proc, *proc.children(recursive=True)]:
                                memory = child.memory_info()
                                peak = max(peak, getattr(memory, "peak_wset", memory.rss))
                            proc.wait(timeout=.1)
                finally:
                    if proc.poll() is None:
                        for child in [*reversed(proc.children(recursive=True)), proc]:
                            with suppress(psutil.NoSuchProcess):
                                child.kill()
                    code = proc.wait()
                    elapsed = time.monotonic()-start
                    accepted = sorted((work/"frames").glob("frame_*.npz"))[1:]
                    steps = 0
                    for path in accepted:
                        with np.load(path) as frame:
                            steps += int(frame["outer"])
                    with (work/"stdout.log").open(errors="replace") as log:
                        rejections = sum(line.startswith("reject ") for line in log)
                    save_json(run_dir/"cost.json", dict(exit_code=code, wall_time_s=elapsed,
                              outer_frames=steps, accepted_segments=len(accepted), bisection_rejections=rejections,
                              ms_per_outer_frame=1000*elapsed/steps if steps else None,
                              peak_ram_mib=peak/2**20 if peak else None, peak_vram_mib=None,
                              ram_method="largest process working set among launcher and descendants"))
        if code:
            raise RuntimeError(f"sticky_ipc exited {code}: {(work/'stderr.log').read_text(errors='replace')[-900:]}")

    def last_accepted_time(self, bundle, work, run_dir):
        path = max((work/"frames").glob("frame_*.npz"), default=None)
        if path:
            with np.load(path) as frame:
                return float(frame["t_s"])
        return None

    def export_standard_trajectory(self, bundle, work, run_dir):
        case = validate(bundle)
        a, stage = load_arrays(bundle, case), case["stages"][0]
        count = len(list((work/"frames").glob("frame_*.npz")))
        write_trajectory(run_dir/"standard_trajectory", case, a, count,
                         frames(work, stage, a), optional=("v",),
                         provenance=dict(solver=self.solver_id, x="unchanged P1 node order", v="backward Euler"))

    def run_audit(self, bundle, work, run_dir):
        if not self.replay.exe.is_file():
            return super().run_audit(bundle, work, run_dir)
        stage = validate(bundle)["stages"][0]
        tr = Trajectory(run_dir/"standard_trajectory")
        steps = stage_steps(stage)
        if tr.nf or not np.array_equal(tr.t[tr.outer], np.arange(steps+1)*stage["dt_s"]):
            raise ValueError("Geometry replay requires the complete dry outer clock")
        with tempfile.TemporaryDirectory(dir=work) as temp:
            root = Path(temp)
            self.replay.prepare_input(bundle, root)
            job = root/stage["name"]
            tr.data["x"][1:].tofile(job/"accepted_x.f64")
            with (job/"accepted_trace.csv").open("w", encoding="ascii") as trace:
                trace.write("step,time_s,pairs\n")
                for i, t in enumerate(tr.t[1:], 1):
                    trace.write(f"{i},{t:.17g},0\n")
            with (job/"outer_frames.csv").open("w", encoding="ascii") as outer:
                outer.write("frame,time_s,segment,pairs\n")
                for i, index in enumerate(tr.outer[1:], 1):
                    outer.write(f"{i},{tr.t[index]:.17g},{index},0\n")
            command = self.replay.command(work, "geometry", ["--audit-material-geometry", job/"input", job],
                                          allow_failure=True)
            row = read_json(work/"geometry.log")
        passed = (command["exit_code"] == 0 and row["completed_frames"] == steps
                  and row["accepted_segments"] == len(tr.t)-1
                  and row["end_s"] == tr.t[-1] and not row["solid_solid_hits"] and not row["tet_segment_failures"])
        return dict(method="independent CPU material geometry replay of all dry P1 chords",
                    passed=bool(passed), replay=self.replay.check_available(),
                    fluid_solid_ccd_hits=None, solid_solid_ccd_hits=row["solid_solid_hits"],
                    tet_inversion_failures=row["tet_segment_failures"], min_endpoint_det_F=row["min_endpoint_det_F"],
                    min_segment_det_F=row["min_segment_det_F"], accepted_segments=row["accepted_segments"])
