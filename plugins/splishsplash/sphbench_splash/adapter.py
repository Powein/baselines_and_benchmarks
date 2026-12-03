from contextlib import suppress
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import psutil
from scipy.spatial.transform import Rotation

from sphbench.adapters import SolverAdapter
from sphbench.io import read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps, validate
from sphbench.trajectory import write_trajectory

from .frames import standard_frames

WORKER = Path(__file__).with_name("worker.py")


def write_points(path, positions, velocities):
    # Classic Houdini GEO, read with the Partio library shipped with SPlisHSPlasH.
    with path.open("w", encoding="ascii") as f:
        f.write(f"PGEOMETRY V5\nNPoints {len(positions)} NPrims 0\nNPointGroups 0 NPrimGroups 0\n"
                "NPointAttrib 1 NVertexAttrib 0 NPrimAttrib 0 NAttrib 0\nPointAttrib\nvelocity 3 vector 0 0 0\n")
        np.savetxt(f, np.column_stack((positions, velocities)), fmt="%.12g %.12g %.12g 1 (%.12g %.12g %.12g)")
        f.write("beginExtra\nendExtra\n")


def disk_emitter(e, dx, length, clock):
    normal = np.asarray(e["normal"], float)
    normal = normal / np.linalg.norm(normal)
    speed = np.dot(e["velocity"], normal)
    width = round(2*e["p1"]/dx)
    if (e["shape"] != "disk" or width < 1 or not np.isclose(e["spacing"], dx)
            or not np.allclose(e["velocity"], speed*normal) or speed <= 0):
        raise ValueError("SPlisHSPlasH requires an axial disk inlet on the particle-spacing lattice")
    grid = np.arange(-(width//2), width//2+1, dtype=float)
    radii = grid**2 + grid[:, None]**2
    if width % 2 == 0 or not np.array_equal(radii <= (width/2)**2, radii <= (e["p1"]/dx)**2*(1+1e-14)):
        raise ValueError("The native disk must reproduce the bundle's centered emission lattice and layer flux")
    axis = np.cross([1., 0., 0.], normal)
    axis = axis/np.linalg.norm(axis) if np.linalg.norm(axis) > 1e-12 else np.array([0., 0., 1.])
    angle = math.acos(np.clip(normal[0], -1., 1.))
    tangent = np.asarray(e["tangent"], float)
    tangent = tangent - np.dot(tangent, normal)*normal
    tangent /= np.linalg.norm(tangent)
    lateral = Rotation.from_rotvec(axis*angle).as_matrix()[:, 1:]
    # Quarter turns preserve this square disk lattice and the upstream axial rotations.
    if not np.isclose(np.max(np.abs(tangent @ lateral)), 1., atol=1e-12, rtol=0.):
        rot = Rotation.from_matrix(np.column_stack((normal, tangent, np.cross(normal, tangent)))).as_rotvec()
        angle = np.linalg.norm(rot)
        axis = rot/angle
    return dict(id="Fluid", type=1, width=width, velocity=float(speed*clock/length),
                translation=(np.asarray(e["origin"])/length).tolist(), rotationAxis=axis.tolist(),
                rotationAngle=angle,
                emitStartTime=e["t_start"]/clock, emitEndTime=e["t_end"]/clock)


class Splash(SolverAdapter):
    def __init__(self, paths):
        self.python = paths.path("splishsplash_python", sys.executable)

    def capabilities(self):
        return dict(fluid=True, rigid_fixed=True, elastic=False, p2p0=False, wetting=True, prescribed_contact_angle=False,
                    prescribed_supports=False, applied_loads=False, emitter_outflow=True,
                    disk_emitters=True, outside_aabb_reuse=True, native_audit=False,
                    continuous_ccd=False, density=True, velocities=True, peak_vram=False)

    def check_available(self):
        try:
            proc = subprocess.run([self.python, "-I", WORKER, "--version"], capture_output=True, text=True, timeout=30)
            if proc.returncode:
                raise RuntimeError((proc.stderr or proc.stdout).strip())
            info = json.loads(proc.stdout)
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
            raise RuntimeError(f"Configure SPHBENCH_SPLISHSPLASH_PYTHON or splishsplash_python in local_paths.json "
                               f"with a Python containing pysplishsplash==3.0.0 and numpy. {self.python}: {exc}") from exc
        info.update(executable_sha256=sha256(info["executable"]), worker_sha256=sha256(WORKER),
                    python=str(self.python), backend="CPU / OpenMP")
        return info

    def prepare_input(self, bundle, work):
        m = validate(bundle)
        a = load_arrays(bundle, m)
        stage = m["stages"][0]
        if (len(m["stages"]) != 1 or stage.get("applied_loads") or stage.get("prescribed_supports")
                or m["counts"]["collision_tetrahedra"] or not m["counts"]["liquid_slots"]):
            raise ValueError("SPlisHSPlasH supports a single fluid stage and stationary rigid walls")
        p = m["physics"]
        opts = m.get("external_baselines", {}).get("splishsplash", {})
        if self.solver_id not in opts:
            raise ValueError(f"Declare external_baselines.splishsplash.{self.solver_id} in the case. "
                             "The SI surface tension and prescribed angles do not determine these coefficients.")
        length, clock = opts.get("length_m", 1.), opts.get("time_s", 1.)
        if not np.isfinite([length, clock]).all() or min(length, clock) <= 0:
            raise ValueError("Invalid SPlisHSPlasH unit conversion")
        dx, nf = p["diameter"], m["counts"]["liquid_slots"]
        if np.any(a["fixed"][:nf]) or not np.all(a["fixed"][nf:]) or np.any(a["v_initial"][nf:]):
            raise ValueError("Only freely moving liquid and stationary walls are supported")
        work.mkdir(parents=True, exist_ok=True)
        active = np.flatnonzero(a.get("active_initial", np.ones(nf, bool)))
        np.save(work / "initial_slots.npy", active)
        models = []
        if len(active):
            positions, velocities = a["x_initial"][active]/length, a["v_initial"][active]*clock/length
            write_points(work / "initial.geo", positions, velocities)
            np.savez(work/"initial_state.npz", position=positions, velocity=velocities)
            models.append(dict(id="Fluid", particleFile="initial.geo"))
        walls = []
        for g in m["groups"]:
            if g["kind"] != "wall":
                continue
            start, count = g["start"], g["count"]
            tri = a["surface"][a["body_id"][a["surface"][:, 0]] == g["id"]] - start + 1
            name = g["name"] + ".obj"
            with (work/name).open("w", encoding="ascii") as f:
                np.savetxt(f, a["x_initial"][start:start+count]/length, fmt="v %.12g %.12g %.12g")
                np.savetxt(f, tri, fmt="f %d %d %d")
            walls.append(dict(geometryFile=name, isDynamic=False, mapResolution=[20, 20, 20]))
        emitters = [disk_emitter(e, dx, length, clock) for e in m["emitters"]]
        duration = stage["duration_s"]
        drains = m["outflows"]
        if drains and (not emitters or len(drains) != 1 or drains[0]["kind"] != "outside_aabb"
                       or drains[0]["t_start"] > 0 or drains[0]["t_end"] < duration-1e-12
                       or not all(e["recycle"] for e in m["emitters"])):
            raise ValueError("SPlisHSPlasH supports a full-window outside-AABB reuse region with recycling disk emitters")
        if not len(active) and not emitters:
            raise ValueError("The bundle contains no liquid source")
        native_dt = stage["dt_s"]/clock
        substeps = max(1, math.ceil(native_dt / opts.get("max_native_dt", native_dt) - 1e-12))
        if any(native_dt/substeps*e["velocity"] > dx/length*(1+1e-6) for e in emitters):
            raise ValueError("Native dt exceeds the disk layer emission period")
        config = dict(pause=False, stopAt=duration/clock, timeStepSize=native_dt/substeps,
                      particleRadius=.5*dx/length, gravitation=[0., p["gravity"]*clock**2/length, 0.],
                      sim2D=False, simulationMethod=4, boundaryHandlingMethod=2, cflMethod=0,
                      kernel=opts.get("kernel", 0), gradKernel=opts.get("kernel", 0), enableZSort=True,
                      DFSPH=opts.get("DFSPH", {}))
        coefficients = opts[self.solver_id]
        material = dict(id="Fluid", density0=p["rho0"], viscosityMethod=0, surfaceTensionMethod=self.method_id,
                        maxEmitterParticles=nf-len(active), emitterReuseParticles=bool(drains))
        material[self.method_name] = coefficients
        if drains:
            for key, side in (("emitterBoxMin", "min"), ("emitterBoxMax", "max")):
                material[key] = (np.asarray(drains[0][side])/length).tolist()
        save_json(work/"scene.json", dict(Configuration=config, Materials=[material], FluidModels=models,
                                          RigidBodies=walls, Emitters=emitters))
        save_json(work/"driver.json", dict(length_m=length, time_s=clock, outer_dt_s=stage["dt_s"],
                                          outer_steps=stage_steps(stage), substeps=substeps, method=self.method_name,
                                          ir_pools=[[e["slot_first"], e["slot_count"]] for e in m["emitters"]],
                                          remove_automatic_emitter_shells=True))
        save_json(work/"parameter_mapping.json", dict(sphipc_si=p, external_selected=self.solver_id,
                  coefficient_source="case",
                  native_material=material, native_configuration=config, length_m=length, time_s=clock))

    def run(self, bundle, work, run_dir, *, timeout_s=None):
        argv = [str(self.python), "-I", "-u", str(WORKER)]
        env = os.environ.copy()
        env.setdefault("OMP_NUM_THREADS", "4")
        save_json(work/"command.json", dict(argv=argv, omp_num_threads=env["OMP_NUM_THREADS"]))
        start, peak = time.monotonic(), 0
        with (work/"stdout.log").open("wb") as out, (work/"stderr.log").open("wb") as err:
            with psutil.Popen(argv, cwd=work, env=env, stdout=out, stderr=err) as proc:
                try:
                    while proc.poll() is None:
                        if timeout_s is not None and time.monotonic()-start >= timeout_s:
                            raise TimeoutError(f"{self.solver_id} reached its {timeout_s:g} s solve budget")
                        try:
                            # A Windows venv launcher starts the real interpreter as a child.
                            for worker in [proc, *proc.children(recursive=True)]:
                                with suppress(psutil.NoSuchProcess):
                                    mem = worker.memory_info()
                                    peak = max(peak, getattr(mem, "peak_wset", mem.rss))
                            proc.wait(timeout=.1)
                        except psutil.TimeoutExpired:
                            continue
                        except psutil.NoSuchProcess:
                            break
                finally:
                    if proc.poll() is None:
                        children = []
                        with suppress(psutil.NoSuchProcess):
                            children = proc.children(recursive=True)
                        for worker in [*reversed(children), proc]:
                            with suppress(psutil.NoSuchProcess):
                                worker.kill()
                        psutil.wait_procs(children, timeout=5)
                    code = proc.wait()
                    elapsed = time.monotonic()-start
                    frames = len(list((work/"frames").glob("frame_*.npz")))
                    advanced = max(0, frames-1)
                    save_json(run_dir/"cost.json", dict(exit_code=code, wall_time_s=elapsed, outer_frames=advanced,
                              ms_per_outer_frame=1000*elapsed/advanced if advanced else None,
                              peak_ram_mib=peak/2**20 if peak else None, peak_vram_mib=None,
                              ram_method="largest worker process working set including launcher descendants"))
        if code:
            raise RuntimeError(f"SPlisHSPlasH exited {code}: {(work/'stderr.log').read_text(errors='replace')[-900:]}")

    def export_standard_trajectory(self, bundle, work, run_dir):
        case = validate(bundle)
        arrays = load_arrays(bundle, case)
        effective = read_json(work/"effective.json")
        mass = np.array(arrays["mass"])
        mass[:case["counts"]["liquid_slots"]] = effective["particle_mass_kg"]
        arrays["mass"] = mass
        steps = stage_steps(case["stages"][0])
        write_trajectory(run_dir/"standard_trajectory", case, arrays, steps+1, standard_frames(case, arrays, work),
                         optional=("active_fluid", "born_fluid", "rho", "v"),
                         provenance=dict(solver=self.solver_id, clock="verified native FP32 endpoints on SI outer grid",
                                         particles="native id and emission lifetime", mass="measured native rest mass"))

    def last_accepted_time(self, bundle, work, run_dir):
        for path in sorted((work/"frames").glob("frame_*.npz"), reverse=True):
            with np.load(path) as frame:
                return float(frame["native_time"])*read_json(work/"driver.json")["time_s"]
        return None


class Jeske(Splash):
    solver_id, method_id, method_name = "jeske23", 4, "Jeske et al. 2023"


class Akinci(Splash):
    solver_id, method_id, method_name = "akinci13", 2, "Akinci et al. 2013"
