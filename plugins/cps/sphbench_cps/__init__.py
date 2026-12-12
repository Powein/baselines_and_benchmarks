"""Historical contact proxy splitting with a read-only IR v2 bridge."""
import json
import os
import platform
import subprocess
import time

import numpy as np

from sphbench.adapters import SolverAdapter
from sphbench.adapters.native import Native, _clock, _stage_input
from sphbench.io import csv_rows, read_json, save_json, sha256
from sphbench.ir import load_arrays, stage_steps, validate
from sphbench.particles import dynamic

REVISION = "e9e4f94ea06682043487a47547cd84483034333b"
SHARED = ("diameter", "rho0", "nu", "gravity", "dhat", "kappa", "friction", "friction_epsv",
          "newton_tol", "max_newton", "ccd_tol")
# Joint-model parameter groups that have no counterpart in the archived equations.
JOINT_ONLY = {"solver", "joint_solid", "repulsion_modulus", "repulsion_cutoff_ratio",
              "surface_tension", "equilibrium_angles", "surface_support_ratio", "surface_smoothing",
              "surface_deficit_deadzone", "surface_area_scale", "wetting_reference_area",
              "solid_contact_model", "fluid_solid_pressure", "fluid_solid_activation",
              "incremental_bulk_modulus", "threads", "adaptive_cfl"}


def parameters(case, mode, project, adaptive):
    p = case["physics"]
    if dynamic(case) or not case["counts"]["liquid_slots"]:
        raise ValueError("CPS needs a fixed, nonempty liquid population without emitters/outflow")
    if p.get("surface_tension") != 0:
        raise ValueError("CPS has no surface tension or wetting. Select a registered zero-tension arm.")
    if p.get("joint_solid", "p1") != "p1" or p.get("adaptive_cfl") or p.get("incremental_bulk_modulus", 0):
        raise ValueError("CPS bridge requires P1, fixed outer steps and zero incremental_bulk_modulus")
    if any(s.get("prescribed_supports") or s.get("applied_loads") for s in case["stages"]):
        raise ValueError("CPS supports static clamps and gravity only, no prescribed_supports or applied_loads")
    unknown = set(p) - set(SHARED) - JOINT_ONLY - {"bulk_modulus"}
    if unknown or case.get("external_baselines", {}).get("cps"):
        raise ValueError(f"Unsupported CPS settings: {sorted(unknown)} or external_baselines.cps")
    shared = {k: p[k] for k in SHARED}
    if (not np.isfinite([*shared.values(), p["bulk_modulus"]]).all() or
            min(p[k] for k in ("diameter", "rho0", "bulk_modulus", "dhat", "kappa", "friction_epsv",
                               "newton_tol", "max_newton", "ccd_tol")) <= 0 or min(p["nu"], p["friction"]) < 0):
        raise ValueError("Invalid CPS material or numerical settings")
    return dict(**shared, solver=mode, fluid_linear="matrixfree", coupling_linear="schur",
                kI=p["bulk_modulus"], gamma=0.5, proxy_project=project, cg_tol=1e-10, max_cg=2000,
                threads=1, adaptive_cfl=adaptive, cfl=0.4, audit_trajectory=True, solid_contact=True)


def check_endpoints(job, stage, counts):
    """Check the accepted streams before exporting or restarting another stage."""
    times, outer = _clock(job, stage)
    n, nf = counts["nodes"], counts["liquid_slots"]
    steps = stage_steps(stage)
    checkpoint = job / "final_state" / f"state_{steps}"
    stamp = read_json(checkpoint / "state.json")
    if stamp["step"] != steps or stamp["time_s"] != times[-1]:
        raise ValueError("CPS checkpoint clock mismatch")
    x = job / "accepted_x.f64"
    if x.stat().st_size != n*24*len(times):
        raise ValueError("Invalid CPS position stream size")
    last = np.fromfile(x, "<f8", offset=(len(times)-1)*n*24)
    if not np.array_equal(last, np.fromfile(checkpoint / "x.bin", "<f8")):
        raise ValueError("CPS position trace does not match its final checkpoint")
    prev = (np.fromfile(x, "<f8", count=n*3, offset=(len(times)-2)*n*24) if len(times) > 1
            else np.fromfile(job / "input/x_initial.bin", "<f8"))
    dt = times[-1] - (times[-2] if len(times) > 1 else 0.)
    v = np.fromfile(checkpoint / "v.bin", "<f8")
    if (v.shape != last.shape or not np.isfinite(v).all() or
            not np.allclose(v, (last-prev)/dt, rtol=1e-9, atol=1e-12)):
        raise ValueError("CPS checkpoint velocity mismatch")
    rho = job / "accepted_rho.f64"
    if rho.stat().st_size != nf*8*len(times):
        raise ValueError("Invalid CPS density stream size")
    with rho.open("rb") as f:
        while len(values := np.fromfile(f, "<f8", count=65536)):
            if not np.isfinite(values).all() or np.any(values <= 0):
                raise ValueError("Invalid CPS endpoint density")
    return checkpoint, outer


class CPS(SolverAdapter):
    solver_id = "cps_xie23"
    mode = "tscp"
    project = False
    adaptive = False

    def __init__(self, paths):
        self.repo = paths.path("cps_repo", paths.root.parent / "baselines/cps-xie23")
        name = "sphipc_next_host" + (".exe" if os.name == "nt" else "")
        # Keep the archived executable and the current independent geometry reader separate.
        self.driver = Native(paths, "cpu")
        self.driver.exe = paths.path("cps_bin", self.repo / "build" / name)
        self.driver.env.update(SPHIPC_CCD_MODE="bounded", SPHIPC_INTERFACE="0", SPHIPC_RESIDENT_FEM="0")
        self.reader = Native(paths, "cpu")

    def capabilities(self):
        return dict(fluid=True, rigid_fixed=True, elastic=True, p2p0=False, wetting=False,
                    prescribed_contact_angle=False, surface_tension=False, prescribed_supports=False,
                    applied_loads=False, emitter_outflow=False, native_audit=False, continuous_ccd=True,
                    independent_geometry_replay=True, density=True, velocities=True, peak_vram=False)

    def check_available(self):
        exe = self.driver.exe
        help_text = "Build plugins/cps with trace.patch and set SPHBENCH_CPS_BIN or cps_bin"
        if not exe.is_file():
            raise FileNotFoundError(f"{help_text}: {exe}")
        result = subprocess.run([exe, "--sphbench-version"], env=self.driver.env, capture_output=True,
                                text=True, timeout=30)
        if result.returncode:
            raise RuntimeError(f"{help_text}: {result.stderr.strip()} (exit {result.returncode})")
        version = json.loads(result.stdout)
        info = version["build"]
        if (version.get("cps_trace") != 2 or info.get("git_commit") != REVISION or
                info.get("solver_id") not in ("next_host", "next_cuda")):
            raise ValueError(f"Expected CPS {REVISION} next_host or next_cuda with trace v2")
        if not self.reader.exe.is_file():
            raise FileNotFoundError("Set SPHBENCH_SPHIPC_CPU for contact health and independent geometry replay")
        info.update(executable=str(exe), executable_sha256=sha256(exe), adapter_sha256=sha256(__file__),
                    cpu=platform.processor(), driver_mode=self.mode, proxy_project=self.project, adaptive_cfl=self.adaptive,
                    cps_trace=version["cps_trace"], geometry_reader=self.reader.check_available())
        if (self.repo / ".git").exists():
            def git(*args):
                return subprocess.check_output(["git", "-C", self.repo, *args], text=True).strip()
            info["source_checkout"] = dict(path=str(self.repo), head=git("rev-parse", "HEAD"),
                                           status=git("status", "--porcelain"),
                                           adapter_cpp_sha256=sha256(self.repo / "benchmarks/cpu_adapter.cpp"))
        return info

    def prepare_input(self, bundle, work):
        m = validate(bundle)
        params = parameters(m, self.mode, self.project, self.adaptive)
        a = load_arrays(bundle, m)
        nf = m["counts"]["liquid_slots"]
        if np.any(a["fixed"][:nf]) or np.any(a["v_initial"][a["fixed"].astype(bool)]):
            raise ValueError("CPS requires free liquid slots and stationary fixed nodes")
        mass = a["mass"][:nf]
        if not np.allclose(mass, mass[0], rtol=1e-12, atol=0):
            raise ValueError("CPS uses a single SPH reference volume and requires equal particle masses")
        v0 = params["diameter"]**3
        save_json(work / "parameter_mapping.json", dict(
            solver=self.solver_id, hashes=m["hashes"], case_physics_SI=m["physics"],
            common_arrays="Unmodified IR positions, velocities, mass, fixed, surface, body_id, tets and tet materials",
            native=params, stages=m["stages"], shared=list(SHARED),
            kI="bulk_modulus in Pa, applied to a two-sided quadratic in linearized J",
            gamma="CPS contact share, inactive for joint control",
            model_specific={k: m["physics"][k] for k in sorted(JOINT_ONLY & m["physics"].keys())},
            differences=["No separate repulsion, wall viscosity, surface energy or contact-angle term",
                         "Cubic density and Spiky gradient with support 2d, nominal reference volume d^3",
                         "CPS distance barrier with particle area, no joint wall_peak scaling",
                         "CPS viscosity omits joint bulk shear correction and wall density completion",
                         "Fixed outer clock, one host thread, no rejection bisection"],
            step_policy="min(remaining, 0.4*d/max_fluid_speed)" if self.adaptive else "fixed dt",
            volume0_m3=v0, mass_over_rho0_d3_range=[float(v/(params["rho0"]*v0)) for v in (mass.min(), mass.max())]))
        return self.reader.prepare_input(bundle, work)

    def run(self, bundle, work, run_dir, *, timeout_s=None):
        m = read_json(bundle / "case.json")
        params = parameters(m, self.mode, self.project, self.adaptive)
        started, checkpoint = time.monotonic(), None
        cost = dict(stages=[], outer_frames=0, accepted_segments=0, peak_vram_mib=None,
                    peak_ram_mib=None, bisection_rejections=None, max_true_linear_residual=None, exit_code=None)
        try:
            for i, stage in enumerate(m["stages"]):
                job = work / stage["name"]
                if i:
                    _stage_input(bundle, job, m, stage, checkpoint)
                steps = stage_steps(stage)
                config = dict(params, dt=stage["dt_s"], steps=steps)
                (job / "cps.ini").write_text("".join(f"{k}={json.dumps(v) if not isinstance(v, str) else v}\n"
                                                  for k, v in config.items()), encoding="ascii")
                budget = None if timeout_s is None else timeout_s - (time.monotonic() - started)
                try:
                    self.driver.command(job, "solver", [job / "input", job], budget)
                finally:
                    record = read_json(job / "solver_command.json")
                    cost["stages"].append(dict(stage=stage["name"], **record))
                    cost["exit_code"] = record.get("exit_code")
                    if record.get("peak_ram_mib") is not None:
                        cost["peak_ram_mib"] = max(record["peak_ram_mib"], cost["peak_ram_mib"] or 0.)
                    if (job / "steps.csv").exists():
                        count = sum(row["accepted"] == "1" for row in csv_rows(job / "steps.csv"))
                        cost["accepted_segments"] += count
                    if (job / "outer_frames.csv").exists():
                        cost["outer_frames"] += sum(1 for _ in csv_rows(job / "outer_frames.csv"))
                checkpoint, outer = check_endpoints(job, stage, m["counts"])
                if not self.adaptive and not outer.all():
                    raise ValueError("Incomplete CPS outer clock")
                for row in csv_rows(job / "linear_solves.csv"):
                    value = float(row["true_relative_residual"])
                    if not np.isfinite(value) or value < 0 or row["status"] not in ("success", "trivial_rhs"):
                        raise ValueError("Invalid CPS linear solve")
                    cost["max_true_linear_residual"] = max(cost["max_true_linear_residual"] or 0., value)
        finally:
            cost["wall_time_s"] = time.monotonic() - started
            nframes = cost["outer_frames"]
            cost["ms_per_outer_frame"] = 1000*cost["wall_time_s"]/nframes if nframes else None
            save_json(run_dir / "cost.json", cost)
        return cost

    def export_standard_trajectory(self, bundle, work, run_dir):
        result = self.reader.export_standard_trajectory(bundle, work, run_dir)
        index = read_json(result / "index.json")
        index["provenance"].pop("wall_force_N", None)
        index["provenance"].update(solver=self.solver_id, source="CPS trace v2")
        save_json(result / "index.json", index)
        return result

    def run_audit(self, bundle, work, run_dir):
        report = self.reader.run_audit(bundle, work, run_dir)
        report.update(method="Independent sphipc_cpu replay of CPS accepted chords and mass",
                      reader_sha256=sha256(self.reader.exe))
        return report

    def last_accepted_time(self, bundle, work, run_dir):
        return self.reader.last_accepted_time(bundle, work, run_dir)


class ProjectedCPS(CPS):
    solver_id = "cps_xie23_psd"
    project = True


class AdaptiveCPS(CPS):
    solver_id = "cps_xie23_cfl"
    adaptive = True


class JointControl(CPS):
    """Same historical equations, full implicit Euler. Not the current joint model."""
    solver_id = "cps_joint_control"
    mode = "joint"
