import csv
import json
import os
import shutil
import subprocess
import tempfile
import time
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import psutil
import trimesh
from scipy.spatial import cKDTree

from . import SolverAdapter
from ..assets.fluid_sampler import signed_distance
from ..io import csv_rows, fingerprint, read_json, save_json, sha256
from ..ir import load_arrays, stage_steps, validate
from ..particles import dynamic, write_boundaries
from ..trajectory import Frame, write_trajectory


def _close(a, b):
    return np.shape(a) == np.shape(b) and np.allclose(a, b, rtol=1e-12, atol=1e-12)


def _mass_audit(bundle, case, job, segments, replay):
    nf = case["counts"]["liquid_slots"]
    arrays = load_arrays(bundle, case)
    mass = arrays["mass"][:nf]
    native = read_json(job / "fluid_mass.json")
    if not dynamic(case):
        expected = float(mass.sum())
        error = max(abs(native[k]-expected) for k in ("initial_kg", "final_kg"))
        passed = native["max_particle_change_kg"] == 0 and error <= expected*1e-10
        return dict(**native, mass_balance_error_kg=error, mass_budget_passed=bool(passed))
    initial = arrays.get("active_initial", np.ones(nf, bool)).astype(bool)
    final = np.fromfile(job / "accepted_active.u8", "u1", nf, offset=(segments-1)*nf).astype(bool)
    measured = dict(initial_kg=float(mass[initial].sum()), final_kg=float(mass[final].sum()),
                    spawned_kg=0., despawned_kg=0.)
    counts = dict(spawn=0, despawn=0)
    upper_exits = 0
    for event in csv_rows(job / "particle_events.csv"):
        kind, slot = event["event_type"], int(event["particle_id"])
        if kind not in counts or not 0 <= slot < nf:
            raise ValueError("Invalid particle event in mass audit")
        counts[kind] += 1
        measured[kind + "ed_kg"] += float(mass[slot])
        if kind == "despawn":
            outlet = case["outflows"][int(event["source_id"])]
            if outlet["kind"] == "outside_aabb" and float(event["y_m"]) > outlet["max"][1]:
                upper_exits += 1
    error = abs(measured["initial_kg"] + measured["spawned_kg"] - measured["despawned_kg"] - measured["final_kg"])
    tol = max(measured["initial_kg"] + measured["spawned_kg"], float(mass.max())) * 1e-10
    passed = (error <= tol and all(abs(native[k] - v) <= tol for k, v in measured.items())
              and native["max_particle_change_kg"] == 0
              and all(counts[k] == replay[k + "ed_particles"] for k in counts))
    return dict(**native, upper_aabb_exits=upper_exits, mass_balance_error_kg=error, mass_budget_passed=passed)


def _wall_loads(files, job, face_groups, ng, times):
    sources = []
    for index, key, labels, values, nids, nvals in (
            ("wall_frames.csv", "rows", "wall_ids.i32", "wall_loads.f64", 3, 8),
            ("accepted_trace.csv", "pairs", "material_contacts.i32", "barrier_reaction.f64", 2, 3)):
        sources.append((csv_rows(job/index), key, files.enter_context((job/labels).open("rb")),
                        files.enter_context((job/values).open("rb")), nids, nvals))
    for step,t in enumerate(times, 1):
        reaction = np.zeros((ng, 3))
        for rows, key, ids, values, nids, nvals in sources:
            row = next(rows, {})
            if int(row.get("step", -1)) != step or not _close(float(row["time_s"]), t):
                raise ValueError("Wall reaction index differs from accepted clock")
            n = int(row[key])
            face = np.fromfile(ids, "<i4", n*nids).reshape(n,nids)[:, -1]
            force = np.fromfile(values, "<f8", n*nvals).reshape(n,nvals)[:, :3]
            if np.any(face < 0) or np.any(face >= len(face_groups)) or not np.isfinite(force).all():
                raise ValueError("Invalid native material reaction")
            np.add.at(reaction, face_groups[face], force)
        yield reaction
    for rows, _, ids, values, _, _ in sources:
        if next(rows, None) is not None or ids.read(1) or values.read(1):
            raise ValueError("Wall reaction trace extends beyond accepted clock")


def _clock(job, stage, *, closed_prefix=False):
    previous, times = 0.0, []
    trace = csv_rows(job / "accepted_trace.csv")
    for row in csv_rows(job / "steps.csv"):
        end = float(row["time_end_s"])
        accepted = next(trace, None)
        if (not accepted or row["accepted"] != "1" or end <= previous or
                not _close([float(row["time_start_s"]), float(row["actual_dt_s"]), float(accepted["time_s"])],
                           [previous, end - previous, end])):
            raise ValueError(f"Inconsistent accepted clock in {job}")
        times.append(end)
        previous = end
    # A timeout can flush the next geometry endpoint before its step and wall records.
    if not closed_prefix and next(trace, None) is not None:
        raise ValueError("Extra accepted segment")
    outer = np.zeros(len(times), bool)
    last = 0
    for i, row in enumerate(csv_rows(job / "outer_frames.csv"), 1):
        j = int(row["segment"])
        if (not last < j <= len(times) or i != int(row["frame"]) or
                not _close([float(row["time_s"]), times[j-1]], [i * stage["dt_s"]] * 2)):
            raise ValueError(f"Inconsistent outer frame in {job}")
        outer[j-1] = True
        last = j
    if closed_prefix and outer.sum() <= stage_steps(stage):
        return np.asarray(times[:last]), outer[:last]
    if last != len(times) or outer.sum() != stage_steps(stage):
        raise ValueError(f"Incomplete stage {job.name}")
    return np.asarray(times), outer


def _stage_input(bundle, job, m, stage, checkpoint=None):
    inputs = job / "input"
    inputs.mkdir(parents=True)
    for key in m["input"]:
        src = bundle / "input" / (key + ".bin")
        if checkpoint and key in ("x_initial", "v_initial"):
            src = checkpoint / (key[0] + ".bin")
        shutil.copyfile(src, inputs / (key + ".bin"))
    steps, c = stage_steps(stage), m["counts"]
    config = dict(m["physics"], dt=stage["dt_s"], steps=steps)
    if config.get("adaptive_cfl"):
        raise ValueError("Prescribed physical outer frames require adaptive_cfl=false")
    with (job / "physics.ini").open("w", encoding="ascii") as f:
        for key, value in config.items():
            f.write(f"{key}={value if isinstance(value, str) else json.dumps(value)}\n")
    dimensions = [c["nodes"], c["liquid_slots"], c["collision_tetrahedra"], c["surface_triangles"], steps, 1, 0, 0]
    (job / "adapter.txt").write_text(" ".join(map(str, dimensions)), encoding="ascii")
    write_boundaries(job, m)
    groups = {g["name"]: g for g in m["groups"]}
    for name in ("prescribed_supports", "applied_loads"):
        if not stage.get(name):
            continue
        with (job / (name + ".txt")).open("w", encoding="ascii") as f:
            for law in stage[name]:
                g = groups[law["body"]]
                span = [g["start"], g["count"]]
                if name == "prescribed_supports":
                    row = [{"translate": 1, "rotate": 2}[law["kind"]], *span, *law["velocity"], *law["origin_m"]]
                else:
                    row = [*span, law["distribution"], law["t0_s"], law["t1_s"], *law["force_N"], *law["slope_N_s"]]
                f.write(" ".join(map(str, row)) + "\n")
    (job / "material_trace.txt").touch()
    (job / "kinematics_trace.txt").touch()


def fluid_clearance(m, a):
    nf = m["counts"]["liquid_slots"]
    points = a["x_initial"][:nf]
    if "active_initial" in a:
        points = points[a["active_initial"].astype(bool)]
    if not len(points):
        return None
    tree = cKDTree(points)
    nearest = None
    for g in m["groups"]:
        if g["kind"] == "fluid":
            continue
        tri = a["surface"][a["body_id"][a["surface"][:, 0]] == g["id"]]
        if not len(tri):
            continue
        indices, faces = np.unique(tri, return_inverse=True)
        mesh = trimesh.Trimesh(a["x_initial"][indices], faces.reshape(-1, 3), process=False)
        # The closest vertex is an upper bound on the minimum surface gap. Only
        # points inside the AABB of a closed solid can contribute a negative gap.
        gap = float(tree.query(mesh.vertices)[0].min())
        if nearest is not None:
            gap = min(gap, nearest)
        inside_box = ((points >= mesh.bounds[0]) & (points <= mesh.bounds[1])).all(axis=1)
        if inside_box.any() and (g["kind"] == "tet" or mesh.is_volume):
            gap = min(gap, float((-signed_distance(mesh, points[inside_box], mesh_units=True)).min()))
        if gap > 0.:
            faces = mesh.triangles
            centers = faces.mean(axis=1)
            radii = np.linalg.norm(faces-centers[:, None], axis=2).max(axis=1)
            unit = float(np.median(mesh.edges_unique_length))
            for start in range(0, len(faces), 32):
                sl = slice(start, start+32)
                candidates = tree.query_ball_point(centers[sl], np.nextafter(radii[sl]+gap, np.inf))
                counts = np.fromiter(map(len, candidates), int, len(candidates))
                if counts.any():
                    ids = np.concatenate([part for part in candidates if part]).astype(int)
                    selected = np.repeat(faces[sl], counts, axis=0)
                    # Translate first so both predicates and distance use facet-local units.
                    local = (selected-points[ids, None])/unit
                    near = trimesh.triangles.closest_point(local, np.zeros((len(ids), 3)))
                    gap = min(gap, float(np.linalg.norm(near, axis=1).min()*unit))
        nearest = gap
    return nearest


class Native(SolverAdapter):
    def __init__(self, paths, backend):
        self.backend, self.solver_id = backend, "sphipc_" + backend
        program = "sphipc_benchmark_cpu" if backend == "cpu" else "sphipc_next"
        self.exe = paths.path(self.solver_id, paths.solver_root / "build" / (program + (".exe" if os.name == "nt" else "")))
        self.env = os.environ.copy()
        if os.name == "nt":
            tools = paths.solver_root / ".tools"
            extra = [tools / "w64devkit/bin", tools / "cuda-12.2/bin"]
            self.env["PATH"] = os.pathsep.join([*(str(p) for p in extra if p.is_dir()), self.env.get("PATH", "")])
            nvrtc = tools / "cuda-12.2/bin/nvrtc64_120_0.dll"
            if nvrtc.exists():
                self.env.setdefault("SPHIPC_NVRTC", str(nvrtc))
            if (tools / "next-cudss/nvidia").exists():
                self.env.setdefault("SPHIPC_CUDA_PACKAGES", str(tools / "next-cudss/nvidia"))
        self.env.pop("SPHIPC_PAIRED_CLOCK", None)

    def capabilities(self):
        return dict(fluid=True, elastic=True, p2p0=True, wetting=True, density=True, velocities=True,
                    native_audit=True, prescribed_supports=True, applied_loads=True, emitter_outflow=True,
                    peak_vram=self.backend == "cuda")

    def check_available(self):
        result = subprocess.run([self.exe, "--backend", self.backend, "--version"], env=self.env,
                                capture_output=True, text=True, timeout=30)
        if result.returncode:
            raise RuntimeError(f"{self.exe} --backend {self.backend}: {(result.stderr or result.stdout).strip()}")
        info = json.loads(result.stdout)
        if info.get("backend") != self.backend:
            raise ValueError(f"Requested {self.backend}, executable reported {info}")
        return dict(info, executable=str(self.exe), executable_sha256=sha256(self.exe))

    def command(self, job, name, args, timeout=None, *, allow_failure=False):
        command = [str(self.exe), *map(str, args)]
        started = time.monotonic()
        report = dict(argv=command)
        save_json(job / (name + "_command.json"), report)
        with (job / (name + ".log")).open("wb") as stdout, (job / (name + ".err")).open("wb") as stderr:
            with psutil.Popen(command, stdout=stdout, stderr=stderr, env=self.env, cwd=job) as proc:
                peak = 0
                try:
                    while proc.poll() is None:
                        if timeout is not None and time.monotonic() - started >= timeout:
                            raise TimeoutError(f"{name} timed out in {job}")
                        try:
                            mem = proc.memory_info()
                            peak = max(peak, getattr(mem, "peak_wset", mem.rss))
                            proc.wait(timeout=0.03)
                        except psutil.TimeoutExpired:
                            continue
                        except psutil.NoSuchProcess:
                            break
                finally:
                    if proc.poll() is None:
                        proc.kill()
                    code = proc.wait()
                    report.update(exit_code=code, wall_time_s=time.monotonic()-started, peak_ram_mib=peak / 2**20 or None)
                    save_json(job / (name + "_command.json"), report)
        if code and not allow_failure:
            err = (job / (name + ".err")).read_text(encoding="utf-8", errors="replace")
            raise RuntimeError(f"{name} exited {code} in {job}: {err[-700:]}")
        return report

    def prepare_input(self, bundle, work):
        m = validate(bundle)
        a = load_arrays(bundle, m, mmap=False)
        stage = m["stages"][0]
        job = work / stage["name"]
        _stage_input(bundle, job, m, stage)
        self.command(job, "contact_health", ["--contact-health", job / "input", job], 120)
        with (job / "contact_health.log").open(encoding="utf-8") as f:
            row, = csv.DictReader(f)
        if dynamic(m) and "active_particles" not in row:
            raise ValueError(f"{self.exe} lacks Phase 0 emitter/outflow support (no active_particles in --contact-health)")
        force = float(row["free_force_l2_N"])
        energy = float(row["energy_J"])
        gap = fluid_clearance(m, a)
        gates = m["preflight"]
        passed = (np.isfinite([force, energy]).all() and energy >= 0 and 0 <= force <= gates["max_rest_force_N"]
                  and (gap is None or gap >= gates["min_fluid_clearance_m"]))
        report = dict(passed=bool(passed), min_fluid_clearance_m=gap, native=row, limits=gates)
        save_json(work / "preflight.json", report)
        if not passed:
            raise ValueError(f"Initial contact gate failed (fluid clearance {gap} m, free rest force {force} N): {work / 'preflight.json'}")
        return report

    def run(self, bundle, work, run_dir, *, timeout_s=None):
        m = read_json(bundle / "case.json")
        n = m["counts"]["nodes"]
        started, checkpoint = time.monotonic(), None
        cost = dict(stages=[], wall_time_s=0, accepted_segments=0, outer_frames=0, bisection_rejections=0,
                    peak_vram_mib=None, peak_ram_mib=None, max_true_linear_residual=None)
        try:
            for i, stage in enumerate(m["stages"]):
                job = work / stage["name"]
                if i:
                    _stage_input(bundle, job, m, stage, checkpoint)
                timeout = None if timeout_s is None else timeout_s - (time.monotonic() - started)
                result = self.command(job, "solver", ["--backend", self.backend, job / "input", job], timeout)
                times, outer = _clock(job, stage)
                checkpoint = job / "final_state" / f"state_{len(times)}"
                positions = job / "accepted_x.f64"
                if positions.stat().st_size != len(times)*n*24:
                    raise ValueError(f"Truncated position stream in {job}")
                last = np.fromfile(positions, "<f8", count=n*3, offset=(len(times)-1)*n*24)
                velocity = np.fromfile(checkpoint / "v.bin", "<f8")
                if (not _close(last, np.fromfile(checkpoint / "x.bin", "<f8")) or velocity.size != n*3 or
                        not np.isfinite(velocity).all() or not _close(read_json(checkpoint / "state.json")["time_s"], times[-1])):
                    raise ValueError(f"Checkpoint inconsistent with accepted state in {job}")
                if dynamic(m):
                    nf = m["counts"]["liquid_slots"]
                    mask = job / "accepted_active.u8"
                    if mask.stat().st_size != len(times)*nf:
                        raise ValueError(f"Truncated accepted activity in {job}")
                    last_active = np.fromfile(mask, "u1", nf, offset=(len(times)-1)*nf)
                    used = np.fromfile(checkpoint / "used.bin", "u1")
                    layers = list(map(int, (checkpoint / "emitter_layers.txt").read_text().split()))
                    if (not np.array_equal(last_active, np.fromfile(checkpoint / "active.bin", "u1"))
                            or used.shape != (nf,) or np.any(used > 1) or np.any(last_active > used)
                            or len(layers) != 1 + len(m["emitters"]) or layers[0] != int(outer.sum()) or min(layers) < 0):
                        raise ValueError(f"Inconsistent dynamic checkpoint in {job}")
                cost["stages"].append(dict(stage=stage["name"], **result))
                cost["outer_frames"] += int(outer.sum())
                cost["accepted_segments"] += len(times)
                cost["bisection_rejections"] += sum(1 for _ in csv_rows(job / "rejections.csv"))
                if result["peak_ram_mib"] is not None:
                    cost["peak_ram_mib"] = max(cost["peak_ram_mib"] or 0., result["peak_ram_mib"])
                if self.backend == "cuda":
                    peak = max(int(row["gpu_peak_bytes"]) for row in csv_rows(job / "joint_timing.csv"))
                    cost["peak_vram_mib"] = max(cost["peak_vram_mib"] or 0., peak / 2**20)
                for row in csv_rows(job / "linear_solves.csv"):
                    if row["status"] in ("success", "trivial_rhs"):
                        value = float(row["true_relative_residual"])
                        if not np.isfinite(value) or value < 0:
                            raise ValueError("Invalid original-system residual")
                        cost["max_true_linear_residual"] = max(cost["max_true_linear_residual"] or 0., value)
        except Exception:
            # A stopped stage may already have durable accepted rows and resource measurements.
            command_file = job / "solver_command.json"
            if (command_file.exists() and not any(s["stage"] == stage["name"] for s in cost["stages"])):
                partial = read_json(command_file)
                cost["stages"].append(dict(stage=stage["name"], **partial))
                if partial.get("peak_ram_mib") is not None:
                    cost["peak_ram_mib"] = max(cost["peak_ram_mib"] or 0., partial["peak_ram_mib"])
                for file, key, marker in (("steps.csv", "accepted_segments", "accepted"),
                                          ("outer_frames.csv", "outer_frames", "segment"),
                                          ("rejections.csv", "bisection_rejections", "reason")):
                    if (job / file).exists():
                        cost[key] += sum(1 for r in csv_rows(job / file) if r.get(marker) and
                                         (marker != "accepted" or r[marker] == "1"))
            raise
        finally:
            cost["wall_time_s"] = time.monotonic() - started
            cost["ms_per_outer_frame"] = 1000 * cost["wall_time_s"] / cost["outer_frames"] if cost["outer_frames"] else None
            cost["vram_source"] = "native tracked device allocations" if self.backend == "cuda" else None
            cost["ram_source"] = "process peak working set" if os.name == "nt" else "process RSS sampled every 30 ms"
            save_json(run_dir / "cost.json", cost)
        return cost

    def export_standard_trajectory(self, bundle, work, run_dir, *, prefix_clocks=None):
        m = read_json(bundle / "case.json")
        a = load_arrays(bundle, m)
        n, nf = m["counts"]["nodes"], m["counts"]["liquid_slots"]
        bounded = prefix_clocks is not None
        clocks = prefix_clocks if bounded else [_clock(work / stage["name"], stage) for stage in m["stages"]]
        pool = dynamic(m)
        ng = len(m["groups"])
        loads = bool(m["counts"]["surface_triangles"]) and all(
            (work/s["name"]/"wall_frames.csv").is_file() for s in m["stages"][:len(clocks)])
        face_groups = a["body_id"][a["surface"][:,0]]

        def frames():
            initial = np.asarray(a.get("active_initial", np.ones(nf, bool)), bool)
            velocity = a["v_initial"].copy()
            velocity[:nf][~initial] = 0
            yield Frame(0., a["x_initial"], velocity, np.full(nf, np.nan), initial, born_fluid=np.zeros(nf, bool),
                        wall_force_N=np.full((ng,3), np.nan) if loads else None)
            offset = 0.
            for i, (stage, (times, outer)) in enumerate(zip(m["stages"], clocks)):
                job = work / stage["name"]
                previous = np.fromfile(job / "input/x_initial.bin", "<f8").reshape(n, 3)
                rho_path = job / "accepted_rho.f64"
                rho_size, required = rho_path.stat().st_size, len(times)*nf*8
                if rho_size < required or (not bounded and rho_size != required):
                    raise ValueError(f"Truncated accepted densities in {job}")
                with ExitStack() as files:
                    xs = files.enter_context((job / "accepted_x.f64").open("rb"))
                    densities = files.enter_context(rho_path.open("rb"))
                    if loads:
                        reactions = _wall_loads(files, job, face_groups, ng, times)
                    if pool:
                        masks = files.enter_context((job / "accepted_active.u8").open("rb"))
                        events = csv.DictReader(files.enter_context((job / "particle_events.csv").open(newline="")))
                        event = next(events, None)
                    prev_t, outer_id = 0., 1
                    for j, t in enumerate(times):
                        born, active = None, None
                        if pool:
                            born = np.zeros(nf, bool)
                            active = np.fromfile(masks, "u1", nf)
                            while event and int(event["outer_frame"]) == outer_id:
                                slot = int(event["particle_id"])
                                if not 0 <= slot < nf or not _close(float(event["time_s"]), prev_t):
                                    raise ValueError("Particle event outside its accepted boundary")
                                if event["event_type"] == "spawn":
                                    # A recycled slot may be active on both sides of the boundary.
                                    previous[slot] = [float(event[k]) for k in ("x_m", "y_m", "z_m")]
                                    born[slot] = True
                                event = next(events, None)
                        x = np.fromfile(xs, "<f8", n*3).reshape(n, 3)
                        v = (x - previous) / (t - prev_t)
                        yield Frame(offset + t, x, v, np.fromfile(densities, "<f8", nf), active, outer[j], i, born,
                                    next(reactions) if loads else None)
                        previous, prev_t = x, t
                        outer_id += int(outer[j])
                    if pool and not bounded and (event or masks.read(1)):
                        raise ValueError("Particle stream extends beyond accepted clock")
                    if loads and not bounded:
                        next(reactions, None)  # Exhaust the indices and check for trailing rows.
                offset += float(times[-1])
        count = 1 + sum(len(t) for t, _ in clocks)
        optional = ("v", "rho", "active_fluid", "born_fluid") if pool else ("v", "rho")
        if loads:
            optional += ("wall_force_N",)
        return write_trajectory(run_dir / "standard_trajectory", m, a, count, frames(), optional,
                                dict(x="native accepted endpoints", v="accepted backward-Euler chord from boundary spawn or preceding pose",
                                     rho="accepted native samples; initial density unavailable (NaN)",
                                     activity="native endpoint mask and birth events" if pool else "all slots active",
                                     wall_force_N="sum of IPC barrier and wall exchange reactions grouped by face body, initial NaN"))

    def _geometry_replay(self, job, logs, name, case):
        args = ["--audit-material-geometry", job/"input"]
        primary = self.command(logs, name, [*args, job], allow_failure=True)
        row = read_json(logs/(name+".log"))
        code = primary["exit_code"]
        linear = row
        if case["physics"]["joint_solid"] == "p2p0" and case["counts"]["collision_tetrahedra"]:
            # The native P2 certificate bounds the curved macro map. The eight straight
            # collision/VTU cells interpolate it differently and need their own certificate.
            with tempfile.TemporaryDirectory(dir=job) as folder:
                shadow = Path(folder)
                for filename in ("adapter.txt", "accepted_x.f64", "accepted_trace.csv", "outer_frames.csv",
                                 "accepted_active.u8", "particle_events.csv", "emitters.txt", "outflows.txt"):
                    source = job/filename
                    if source.is_file():
                        try:
                            os.link(source, shadow/filename)
                        except OSError:
                            shutil.copyfile(source, shadow/filename)
                config = (job/"physics.ini").read_text(encoding="ascii").splitlines()
                config[config.index("joint_solid=p2p0")] = "joint_solid=p1"
                (shadow/"physics.ini").write_text("\n".join(config)+"\n", encoding="ascii")
                other = self.command(logs, name+"_linear_cells", [*args, shadow], allow_failure=True)
            linear = read_json(logs/(name+"_linear_cells.log"))
            for field in ("accepted_segments", "completed_frames", "expected_frames", "end_s",
                          "fluid_solid_hits", "solid_solid_hits"):
                if row[field] != linear[field]:
                    raise ValueError(f"Material and linear-cell geometry replay disagree on {field} in {job}")
            code = code or other["exit_code"]
        row["linear_collision_tet_failures"] = linear["tet_segment_failures"]
        row["min_linear_collision_endpoint_det_F"] = linear["min_endpoint_det_F"]
        row["min_linear_collision_segment_det_F"] = linear["min_segment_det_F"]
        return code, row

    def prepare_prefix_review(self, run):
        """Build a separate portable review through the last certified outer boundary."""
        from ..metrics import measure

        bundle, work, review = run/"case_bundle", run/"native_raw", run/"accepted_prefix"
        meta = read_json(run/"run_meta.json")
        case = validate(bundle)
        if meta["status"] != "partial" or meta.get("failure_phase") != "solve" or fingerprint(case) != meta["case_sha256"]:
            raise ValueError("Prefix review requires an interrupted solve and its original input")
        cached = (review/"summary.json").is_file()
        if cached and (case["physics"]["joint_solid"] != "p2p0" or
                       "linear_collision_tet_failures" in read_json(review/"audit.json")):
            return review
        if self.check_available()["executable_sha256"] != meta["solver_version"]["executable_sha256"]:
            raise ValueError("Prefix replay requires the recorded solver executable")
        with tempfile.TemporaryDirectory(dir=run) as temp:
            staged = Path(temp)/"accepted_prefix"
            staged.mkdir()
            clocks, certificates = [], []
            for stage in case["stages"]:
                job = work/stage["name"]
                steps = job/"steps.csv"
                if not steps.is_file() or next(csv_rows(steps), None) is None:
                    break
                times, outer = _clock(job, stage, closed_prefix=True)
                if not len(times):
                    break
                label = "geometry_"+stage["name"]
                code, cert = self._geometry_replay(job, staged, label, case)
                full = int(outer.sum()) == stage_steps(stage)
                if (code != int(not full) or cert["expected_frames"] != stage_steps(stage) or
                        cert["completed_frames"] != int(outer.sum()) or cert["accepted_segments"] < len(times) or
                        (full and cert["accepted_segments"] != len(times)) or
                        not times[-1]-1e-12 <= cert["end_s"] <= times[-1]+stage["dt_s"]+1e-12 or
                        (cert["accepted_segments"] == len(times) and not _close(cert["end_s"], times[-1])) or
                        any(cert[k] for k in ("fluid_solid_hits", "solid_solid_hits", "tet_segment_failures",
                                              "linear_collision_tet_failures")) or
                        cert.get("spawn_clearance_failures", 0)):
                    raise ValueError(f"Independent geometry replay failed for {job}")
                clocks.append((times, outer))
                certificates.append(dict(stage=stage["name"], reviewed_segments=len(times), reviewed_end_s=times[-1], **cert))
                if not full:
                    break
            if not clocks:
                raise ValueError("No closed outer boundary available for prefix review")
            shutil.copytree(bundle, staged/"case_bundle")
            for name in ("capabilities.json","cost.json","run_meta.json"):
                shutil.copyfile(run/name, staged/name)
            audit = dict(method="independent native geometry replay of the accepted prefix",
                         passed=True, full_window=False, stages=certificates,
                         fluid_solid_ccd_hits=sum(c["fluid_solid_hits"] for c in certificates),
                         solid_solid_ccd_hits=sum(c["solid_solid_hits"] for c in certificates),
                         tet_inversion_failures=sum(c["tet_segment_failures"] for c in certificates),
                         linear_collision_tet_failures=sum(c["linear_collision_tet_failures"] for c in certificates))
            if dynamic(case):
                audit["spawn_clearance_failures"] = sum(c["spawn_clearance_failures"] for c in certificates)
            save_json(staged/"audit.json", audit)
            if cached:
                previous = read_json(review/"audit.json")["stages"]
                def signature(rows):
                    return [(r["stage"], r["reviewed_segments"], r["reviewed_end_s"]) for r in rows]
                if signature(previous) != signature(certificates) or fingerprint(validate(review/"case_bundle")) != fingerprint(case):
                    raise ValueError("Cached prefix does not match the re-audited input and clock")
                for log in staged.glob("geometry_*"):
                    shutil.copyfile(log, review/log.name)
                save_json(review/"audit.json", audit)
                measure(review)
                return review
            self.export_standard_trajectory(bundle, work, staged, prefix_clocks=clocks)
            if measure(staged)["status"] != "partial":
                raise ValueError("Prefix review must preserve the original unfinished physical window")
            try:
                staged.rename(review)
            except OSError:
                if not (review/"summary.json").is_file():
                    raise
        return review

    def run_audit(self, bundle, work, run_dir):
        m = read_json(bundle / "case.json")
        results, passed = [], True
        method = "native independent accepted-segment replay"
        for stage in m["stages"]:
            job = work / stage["name"]
            try:
                code, row = self._geometry_replay(job, job, "geometry_audit", m)
            except (ValueError, OSError) as exc:
                errors = [p.read_text(encoding="utf-8", errors="replace").strip()
                          for p in job.glob("geometry_audit*.err")]
                error = " ".join(filter(None, errors)) or str(exc)
                return dict(method=method, passed=False, stages=[*results, dict(stage=stage["name"], error=error)])
            count, _ = _clock(job, stage)
            passed &= (code == 0 and row["completed_frames"] == stage_steps(stage) and
                       row["accepted_segments"] == len(count) and _close(row["end_s"], stage["duration_s"]) and
                       not any(row[k] for k in ("fluid_solid_hits", "solid_solid_hits", "tet_segment_failures",
                                                "linear_collision_tet_failures")))
            if m["counts"]["liquid_slots"]:
                try:
                    budget = _mass_audit(bundle, m, job, len(count), row)
                except (KeyError, ValueError, OSError) as exc:
                    return dict(method=method, passed=False, stages=[*results, dict(stage=stage["name"], **row, mass_error=str(exc))])
                row.update(budget)
                passed &= row["mass_budget_passed"]
                if dynamic(m):
                    passed &= row["spawn_clearance_failures"] == 0
            results.append(dict(stage=stage["name"], **row))
        has_tet = m["counts"]["collision_tetrahedra"] > 0
        report = dict(method=method, passed=bool(passed), stages=results,
                    fluid_solid_ccd_hits=sum(r["fluid_solid_hits"] for r in results) if m["counts"]["liquid_slots"] and m["counts"]["surface_triangles"] else None,
                    solid_solid_ccd_hits=sum(r["solid_solid_hits"] for r in results) if m["counts"]["surface_triangles"] else None,
                    tet_inversion_failures=sum(r["tet_segment_failures"] for r in results) if has_tet else None,
                    linear_collision_tet_failures=sum(r["linear_collision_tet_failures"] for r in results) if has_tet else None,
                    min_linear_collision_segment_det_F=min(r["min_linear_collision_segment_det_F"] for r in results) if has_tet else None,
                    min_endpoint_det_F=min(r["min_endpoint_det_F"] for r in results) if has_tet else None,
                    min_segment_det_F=min(r["min_segment_det_F"] for r in results) if has_tet else None)
        if dynamic(m):
            for key in ("spawn_clearance_failures", "spawned_particles", "despawned_particles", "max_active_particles", "upper_aabb_exits",
                        "initial_kg", "spawned_kg", "despawned_kg", "final_kg", "mass_balance_error_kg", "mass_budget_passed"):
                report[key] = results[0][key]
        elif m["counts"]["liquid_slots"]:
            report.update(initial_kg=results[0]["initial_kg"], final_kg=results[-1]["final_kg"],
                          mass_balance_error_kg=max(r["mass_balance_error_kg"] for r in results),
                          mass_budget_passed=all(r["mass_budget_passed"] for r in results))
        return report

    def last_accepted_time(self, bundle, work, run_dir):
        offset = 0.
        for stage in read_json(bundle / "case.json")["stages"]:
            steps = work / stage["name"] / "steps.csv"
            if not steps.exists():
                break
            end = 0.
            for row in csv_rows(steps):
                if row.get("accepted") == "1" and row.get("time_end_s"):
                    end = float(row["time_end_s"])
            offset += end
            if not _close(end, stage["duration_s"]):
                break
        return offset
