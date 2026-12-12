"""Qiao, Wei & Xu (arXiv:2607.16670), one liquid and one fixed plate."""
import json
import math
import os
import subprocess

import numpy as np

from sphbench.adapters import SolverAdapter
from sphbench.adapters.native import Native, _clock
from sphbench.io import read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps, validate
from sphbench.particles import dynamic
from sphbench.trajectory import Frame, write_trajectory


def parameters(m, a):
    p, stages = m["physics"], m["stages"]
    nf = m["counts"]["liquid_slots"]
    if (not nf or dynamic(m) or m["counts"]["nodes"] != nf+4 or len(stages) != 1 or
            stages[0].get("prescribed_supports") or stages[0].get("applied_loads") or
            m["counts"]["collision_tetrahedra"] or m["counts"]["surface_triangles"] != 2 or
            np.any(a["fixed"][:nf]) or not np.all(a["fixed"][nf:]) or np.any(a["v_initial"][nf:]) or
            np.any(a["surface_material"]) or len(p["equilibrium_angles"]) != 1 or p["friction"] or
            p["adaptive_cfl"] or p.get("incremental_bulk_modulus", 0.)):
        raise ValueError("Expected one stationary, uniformly coated rectangular floor and fixed liquid inventory")
    wall = a["x_initial"][nf:]
    lo, hi = wall.min(0), wall.max(0)
    faces = a["surface"] - nf
    if (np.any(faces < 0) or np.any(faces > 3) or lo[1] != hi[1] or
            set(map(tuple, wall[:, [0, 2]])) != {(x, z) for x in (lo[0], hi[0]) for z in (lo[2], hi[2])} or
            len(np.unique(wall, axis=0)) != 4 or np.any(a["x_initial"][:nf, 1] <= lo[1])):
        raise ValueError("Expected horizontal rectangle below the liquid")
    shared = list(set(faces[0]) & set(faces[1]))
    if (len(shared) != 2 or len(np.unique(faces)) != 4 or
            not np.array_equal(abs(wall[shared[0]]-wall[shared[1]]), hi-lo)):
        raise ValueError("Plate faces must share a diagonal")
    if np.any(a["mass"][:nf] != a["mass"][0]):
        raise ValueError("Only equal liquid masses are supported")
    dx, rho, gamma, angle = p["diameter"], p["rho0"], p["surface_tension"], p["equilibrium_angles"][0]
    if (not np.isfinite([dx, rho, gamma, angle, p["nu"], p["gravity"]]).all() or
            min(dx, rho) <= 0 or min(gamma, p["nu"]) < 0 or not 0 <= angle <= 180):
        raise ValueError("Invalid SI material")
    settings = m.get("external_baselines", {}).get("qiao", {}).get("qiao26", {})
    divisor = settings.get("dt_divisor", 1)
    if set(settings)-{"dt_divisor"} or type(divisor) is not int or divisor not in (1, 2):
        raise ValueError("Only dt_divisor=1 or 2 supported")
    # Same speed scale as the authors' static example, increased if the initial speed is nonzero.
    c = 10*(1+float(np.linalg.norm(a["v_initial"][:nf], axis=1).max()))
    outer = stages[0]["dt_s"]
    radius = 4*dx
    sub = math.ceil(outer/(.062*radius/c))*divisor
    width = np.ceil((hi-lo)[[0, 2]]/dx-1e-10).astype(int)
    return dict(nf=nf, dx_m=dx, rho0_kg_m3=rho, c_m_s=c, mu_Pa_s=p["nu"]*rho, g_m_s2=p["gravity"],
                sigma_N_m=gamma, contact_angle_deg=angle, origin_m=lo.tolist(), ghost_extent_xz=width.tolist(),
                frames=stage_steps(stages[0]), outer_s=outer, substeps=sub, substep_s=outer/sub, dt_divisor=divisor,
                alpha_adh=.5*(1+math.cos(math.radians(angle))), cohesion_radius_m=radius,
                wendland_radius_m=radius/1.8, M1_m=31*radius/70, eos_bulk_Pa=rho*c*c, tait_exponent=7,
                artificial_viscosity=.08, xsph=.5, ghost_mass_kg=rho*dx**3,
                liquid_mass_per_particle_kg=float(a["mass"][0]))


def frames(job, m, a):
    times, outer = _clock(job, m["stages"][0])
    n, nf = m["counts"]["nodes"], m["counts"]["liquid_slots"]
    def stream(key, width):
        file = job / ("accepted_"+key+".f64")
        if file.stat().st_size != len(times)*width*8:
            raise ValueError(f"Invalid {key} stream size")
        return np.memmap(file, mode="r", dtype="<f8", shape=(len(times), width))
    x, v, rho = stream("x", n*3), stream("v", n*3), stream("rho", nf)
    active = np.ones(nf, bool)
    yield Frame(0., a["x_initial"], a["v_initial"], np.full(nf, m["physics"]["rho0"]), active)
    for i, time in enumerate(times):
        xyz, vel = x[i].reshape(n, 3), v[i].reshape(n, 3)
        if (not np.array_equal(xyz[nf:], a["x_initial"][nf:]) or np.any(vel[nf:]) or
                not np.isfinite(rho[i]).all() or np.any(rho[i] <= 0)):
            raise ValueError("Nonphysical density or moving rigid plane")
        yield Frame(time, xyz, vel, rho[i], active, outer=bool(outer[i]), stage=0)


class Qiao(SolverAdapter):
    solver_id = "qiao26"

    def __init__(self, paths):
        self.reader = Native(paths, "cpu")
        self.worker = Native(paths, "cpu")
        exe = "qiao.exe" if os.name == "nt" else "qiao"
        self.worker.exe = paths.path("qiao_bin", paths.root.parent/"baselines"/"qiao26"/exe)

    def capabilities(self):
        return dict(fluid=True, rigid_fixed=True, elastic=False, wetting=True, surface_tension=True,
                    prescribed_contact_angle=True, prescribed_supports=False, applied_loads=False,
                    velocities=True, density=True, emitter_outflow=False, native_audit=False,
                    continuous_ccd=False, independent_geometry_replay=True, peak_vram=False)

    def check_available(self):
        exe = self.worker.exe
        if not exe.is_file():
            raise FileNotFoundError(f"Build plugins/qiao/native and set SPHBENCH_QIAO_BIN: {exe}")
        info = json.loads(subprocess.check_output([exe, "--version"], timeout=20, env=self.worker.env))
        if info.get("method") != self.solver_id or info.get("revision") != 1:
            raise ValueError("Use the Qiao v1 CUDA executable")
        return dict(info, executable=str(exe), executable_sha256=sha256(exe),
                    adapter_sha256=sha256(__file__), geometry_reader=self.reader.check_available())

    def prepare_input(self, bundle, work):
        m = validate(bundle)
        q = parameters(m, load_arrays(bundle, m))
        result = self.reader.prepare_input(bundle, work)
        save_json(work/"parameter_mapping.json", dict(
            inputs=m["hashes"], ir=m["physics"], native=q, source="10.5281/zenodo.21404140",
            differences=["Rigid plate discretized as fixed ghost sites, cubic wall pressure interpolation",
                         "Tait EOS, artificial viscosity, XSPH transport and explicit PEC",
                         "No IPC step, native repulsion, wall_peak pressure, FEM or energy-based wall viscosity"]))
        values = [q["nf"], q["dx_m"], q["rho0_kg_m3"], q["c_m_s"], q["mu_Pa_s"], q["g_m_s2"],
                  q["sigma_N_m"], q["contact_angle_deg"], *q["origin_m"], *q["ghost_extent_xz"],
                  q["frames"], q["outer_s"], q["substeps"]]
        (work/m["stages"][0]["name"]/"qiao.txt").write_text(" ".join(map(str, values))+"\n", encoding="ascii")
        return result

    def run(self, bundle, work, run_dir, *, timeout_s=None):
        m = read_json(bundle/"case.json")
        job = work/m["stages"][0]["name"]
        try:
            self.worker.command(job, "solver", [], timeout_s)
        finally:
            cost = read_json(job/"solver_command.json")
            for target, file in (("outer_frames","outer_frames.csv"), ("accepted_segments","steps.csv")):
                cost[target] = 0
                if (job/file).is_file():
                    with (job/file).open() as f:
                        cost[target] = max(sum(1 for _ in f)-1, 0)
            if cost["outer_frames"]:
                cost["ms_per_outer_frame"] = 1000*cost["wall_time_s"]/cost["outer_frames"]
            save_json(run_dir/"cost.json", cost)
        return cost

    def export_standard_trajectory(self, bundle, work, run_dir):
        m = read_json(bundle/"case.json")
        stage, = m["stages"]
        q = read_json(work/"parameter_mapping.json")["native"]
        times, outer = _clock(work/stage["name"], stage)
        expected = np.arange(1,q["frames"]*q["substeps"]+1)
        if (len(times) != len(expected) or not np.array_equal(outer, expected % q["substeps"] == 0)
                or not np.allclose(times, expected*q["substep_s"], atol=1e-14, rtol=0)):
            raise ValueError("Unexpected Qiao substep schedule")
        a = load_arrays(bundle, m)
        return write_trajectory(run_dir/"standard_trajectory", m, a, q["frames"]*q["substeps"]+1,
                                frames(work/stage["name"], m, a), ("v", "rho", "active_fluid"),
                                dict(solver=self.solver_id, v="PEC physical velocity, distinct from XSPH advection",
                                     rho="Continuity equation and Tait EOS", source="all corrected endpoints"))

    def run_audit(self, bundle, work, run_dir):
        audit = self.reader.run_audit(bundle, work, run_dir)
        audit.update(method="sphipc_cpu independent replay of Qiao corrected endpoints and frozen plate",
                     reader_sha256=sha256(self.reader.exe), solid_solid_ccd_hits=None)
        return audit

    def last_accepted_time(self, bundle, work, run_dir):
        return self.reader.last_accepted_time(bundle, work, run_dir)
