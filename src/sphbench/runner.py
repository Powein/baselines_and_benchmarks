import datetime as dt
import platform
import shutil
import subprocess
import tempfile
import uuid
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from .adapters import adapters
from .io import fingerprint, identifier, read_json, save_json, sha256
from .ir import build, validate, verify_controls
from .metrics import measure
from .particles import dynamic


def run_id():
    return dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ_") + uuid.uuid4().hex[:8]


def bench_revision(root):
    try:
        package = version("sphandipc-bench")
    except PackageNotFoundError:
        package = None
    info = dict(package_version=package, git_commit=None, dirty=None)
    if (root / ".git").exists():
        try:
            head = subprocess.check_output(["git", "-C", root, "rev-parse", "--verify", "HEAD"], stderr=subprocess.DEVNULL)
            status = subprocess.check_output(["git", "-C", root, "status", "--porcelain"], stderr=subprocess.DEVNULL)
            info.update(git_commit=head.decode("ascii").strip(), dirty=bool(status.strip()))
        except (FileNotFoundError, subprocess.CalledProcessError):
            pass
    return info


class RunFailure(RuntimeError):
    def __init__(self, run, phase, status, cause):
        self.run, self.phase, self.status = run, phase, status
        super().__init__(f"{phase} failed; evidence in {run}: {cause}")


def execute(paths, bundle, solver, root, *, preview=True, review=False, with_tets=False, timeout_s=None):
    m = validate(bundle)
    adapter = adapters(paths)[identifier(solver)]
    run = (Path(root) / m["case_id"] / m["arm_id"] / solver / m["resolution"] / run_id()).resolve()
    run.mkdir(parents=True)
    (run / ".gitignore").write_text("*\n", encoding="ascii")
    work, archived = run / "native_raw", run / "case_bundle"
    work.mkdir()
    started = dt.datetime.now(dt.timezone.utc)
    meta = dict(status="running", solver=solver, started_utc=started.isoformat(), retention="full",
                benchmark_version=bench_revision(paths.root),
                case_sha256=fingerprint(m), host=platform.node(), platform=platform.platform(),
                processor=platform.processor(), python=platform.python_version())
    save_json(run / "run_meta.json", meta)
    capabilities = adapter.capabilities()
    save_json(run / "capabilities.json", capabilities)
    phase = "availability"
    try:
        shutil.copytree(bundle, archived)
        meta["solver_version"] = adapter.check_available()
        save_json(run / "run_meta.json", meta)
        phase = "preflight"
        if dynamic(m) and not capabilities.get("emitter_outflow"):
            raise ValueError(f"{solver} lacks emitter_outflow")
        adapter.prepare_input(archived, work)
        phase = "solve"
        adapter.run(archived, work, run, timeout_s=timeout_s)
        phase = "standard_trajectory"
        adapter.export_standard_trajectory(archived, work, run)
        phase = "audit"
        audit = adapter.run_audit(archived, work, run)
        save_json(run / "audit.json", audit)
        version = meta["solver_version"]
        if "executable_sha256" in version and sha256(version["executable"]) != version["executable_sha256"]:
            raise RuntimeError("Solver executable changed during this run")
        phase = "measure"
        summary = measure(run)
        if summary["status"] != "completed":
            phase = "audit" if not audit["passed"] else "physical_window"
            raise ValueError(f"{phase} failed: {run / 'summary.json'}")
        if preview:
            from .visuals import render
            phase = "preview"
            render([run], run / "preview")
        if review or with_tets:
            from .review import export_review
            phase = "review"
            export_review(run, with_tets=with_tets)
        meta["status"] = "completed"
    except Exception as exc:
        end = adapter.last_accepted_time(bundle, work, run)
        target = sum(s["duration_s"] for s in m["stages"])
        status = "partial" if end is not None and 0 < end < target-1e-14 else "failed"
        meta.update(status=status, failure_phase=phase, error=str(exc), last_accepted_time_s=end)
        partial = read_json(run / "summary.json") if (run / "summary.json").exists() else {}
        partial.update(case=m["case_id"], arm=m["arm_id"], solver=solver, resolution=m["resolution"],
                       status=status, final_time_s=end, target_time_s=target, completed_ratio=end/target if end is not None else None,
                       failure_phase=phase, reason=str(exc))
        save_json(run / "summary.json", partial)
        raise RunFailure(run, phase, status, exc) from exc
    finally:
        meta["finished_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
        save_json(run / "run_meta.json", meta)
    return run


def suite(paths, spec, root, *, solvers=None, verify_only=False, window_s=None, **options):
    suite_id = identifier(spec["suite_id"])
    out = (Path(root) / suite_id / run_id()).resolve()
    out.mkdir(parents=True)
    (out / ".gitignore").write_text("*\n", encoding="ascii")
    selected = solvers or spec["solvers"]
    if not selected or len(set(selected)) != len(selected):
        raise ValueError("Suite requires distinct solver IDs")
    arms = spec["arms"]
    record = dict(status="checking_controls", definition=spec, solvers=selected, runs=[], solver_versions={},
                  benchmark_version=bench_revision(paths.root), host=platform.node())
    try:
        record["validation_window_s"] = window_s
        bundles = {arm: build(paths, spec["case_id"], arm, spec["resolution"], out / "bundles" / identifier(arm), window_s)
                   for arm in arms}
        record["controls"] = verify_controls(bundles.values(), spec["baseline_arm"], spec["varied_fields"],
                                             spec.get("expected_invariants", ()))
        record["status"] = "verified"
        save_json(out / "suite_manifest.json", record)
        if verify_only:
            native = adapters(paths)["sphipc_cpu"]
            record["preflight"] = {}
            for arm, bundle in bundles.items():
                if native.exe.is_file():
                    with tempfile.TemporaryDirectory(dir=out) as temp:
                        try:
                            report = native.prepare_input(bundle, Path(temp))
                        finally:
                            if (Path(temp) / "preflight.json").is_file():
                                shutil.copyfile(Path(temp) / "preflight.json", bundle / "preflight.json")
                else:
                    report = dict(passed=None, reason="CPU executable unavailable")
                    save_json(bundle / "preflight.json", report)
                record["preflight"][arm] = report["passed"]
            return out
        record["status"] = "running"
        save_json(out / "suite_manifest.json", record)
        for arm, bundle in bundles.items():
            for solver in selected:
                try:
                    run = execute(paths, bundle, solver, out, **options)
                except RunFailure as exc:
                    entry = dict(arm=arm, solver=solver, status=exc.status, path=exc.run.relative_to(out).as_posix())
                    record["runs"].append(entry)
                    if exc.phase != "solve" or options.get("timeout_s") is None or not isinstance(exc.__cause__, TimeoutError):
                        raise
                    entry["timeout_s"] = options["timeout_s"]
                    save_json(out / "suite_manifest.json", record)
                    continue
                record["runs"].append(dict(arm=arm, solver=solver, status="completed", path=run.relative_to(out).as_posix()))
                version = read_json(run / "run_meta.json")["solver_version"]
                previous = record["solver_versions"].setdefault(solver, version)
                if previous.get("executable_sha256") != version.get("executable_sha256"):
                    raise RuntimeError(f"Solver binary changed across controlled arms: {solver}")
                save_json(out / "suite_manifest.json", record)
        from .visuals import compare
        timed_out = [r for r in record["runs"] if "timeout_s" in r]
        if timed_out:
            record["status"] = "partial"
            record["reason"] = "Solve budget reached: " + ", ".join(f"{r['arm']}/{r['solver']}" for r in timed_out)
            save_json(out / "suite_manifest.json", record)
        if not any(r["arm"] == spec["baseline_arm"] for r in timed_out):
            compare(out)
        if not timed_out:
            record["status"] = "completed"
    except Exception as exc:
        record.update(status="failed", reason=str(exc))
        raise
    finally:
        save_json(out / "suite_manifest.json", record)
    if timed_out:
        raise RuntimeError(f"{record['reason']}. Results in {out}")
    return out
