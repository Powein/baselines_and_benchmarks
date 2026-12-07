import imageio_ffmpeg
import meshio
import numpy as np
import pytest

from sphbench.adapters import adapters
from sphbench.adapters.native import _clock
from sphbench.cases import construct, description
from sphbench.cli import main
from sphbench.io import Paths, read_json, save_json, sha256
from sphbench.ir import write_bundle
from sphbench.metrics import measure
from sphbench.trajectory import Trajectory


def test_inconsistent_accepted_interval(tmp_path):
    (tmp_path / "steps.csv").write_text("accepted,time_start_s,time_end_s,actual_dt_s\n1,0,.1,.05\n")
    (tmp_path / "accepted_trace.csv").write_text("time_s\n.1\n")
    with pytest.raises(ValueError, match="accepted clock"):
        _clock(tmp_path, {"name": "bad", "duration_s": .1, "dt_s": .1})


def test_partial_preview_uses_closed_frames_when_geometry_flushes_first(tmp_path):
    stage = {"name": "advance", "duration_s": .3, "dt_s": .1}
    (tmp_path / "steps.csv").write_text("accepted,time_start_s,time_end_s,actual_dt_s\n1,0,.1,.1\n1,.1,.14,.04\n")
    (tmp_path / "accepted_trace.csv").write_text("time_s\n.1\n.14\n.2\n")
    (tmp_path / "outer_frames.csv").write_text("frame,time_s,segment\n1,.1,1\n")
    times, outer = _clock(tmp_path, stage, closed_prefix=True)
    np.testing.assert_allclose(times, [.1])
    np.testing.assert_array_equal(outer, [True])
    with pytest.raises(ValueError, match="Extra accepted segment"):
        _clock(tmp_path, stage)


def test_bisected_clock_preserves_accepted_and_outer_samples(tmp_path):
    (tmp_path / "steps.csv").write_text(
        "accepted,time_start_s,time_end_s,actual_dt_s\n1,0,.04,.04\n1,.04,.1,.06\n1,.1,.2,.1\n")
    (tmp_path / "accepted_trace.csv").write_text("time_s\n.04\n.1\n.2\n")
    (tmp_path / "outer_frames.csv").write_text("frame,time_s,segment\n1,.1,2\n2,.2,3\n")
    times, outer = _clock(tmp_path, {"name": "split", "duration_s": .2, "dt_s": .1})
    np.testing.assert_allclose(times, [.04, .1, .2])
    np.testing.assert_array_equal(outer, [False, True, True])


def test_cpu_full_chain(tmp_path, monkeypatch):
    paths = Paths()
    if not adapters(paths)["sphipc_cpu"].exe.is_file():
        pytest.skip("SPHBENCH_SPHIPC_CPU executable unavailable")
    assert main(["run", "smoke_drop", "--solver", "sphipc_cpu", "--runs-root", str(tmp_path), "--with-tets"]) == 0
    summary_path, = tmp_path.rglob("summary.json")
    run = summary_path.parent
    summary, audit = read_json(summary_path), read_json(run / "audit.json")
    assert summary["status"] == "completed" and summary["peak_vram_mib"] is None
    assert summary["final_time_s"] == pytest.approx(.0025) and summary["active_liquid_mass_drift_rel"] == 0
    assert audit["passed"]
    assert [audit[k] for k in ("fluid_solid_ccd_hits", "solid_solid_ccd_hits", "tet_inversion_failures")] == [0, 0, 0]
    tr = Trajectory(run / "standard_trajectory")
    assert len(tr.outer) == 11 and len(tr.t) >= 11 and tr.data["rho"].shape == (len(tr.t), tr.nf)
    assert np.isnan(tr.frame(0).rho).all() and np.isfinite(tr.frame(-1).rho).all()
    work = run / "native_raw"
    assert read_json(work / "preflight.json")["passed"]
    checkpoint = work / "approach/final_state" / f"state_{audit['stages'][0]['accepted_segments']}"
    for key in ("x", "v"):
        assert sha256(checkpoint / (key + ".bin")) == sha256(work / "slide/input" / (key + "_initial.bin"))
    assert (work / "slide/wall_loads.f64").stat().st_size > 0
    assert (work / "slide/support_motion.csv").is_file()
    assert (work / "slide/checkpoints").is_dir()
    assert (run / "preview/keyframes_sheet.png").read_bytes().startswith(b"\x89PNG")
    assert (run / "preview/curves.png").read_bytes().startswith(b"\x89PNG")
    video = imageio_ffmpeg.read_frames(str(run / "preview/preview.mp4"))
    try:
        assert next(video)["size"][0] > 0
        assert sum(1 for _ in video) == 11
    finally:
        video.close()
    last = read_json(run / "review_seq/sequence_manifest.json")["frames"][-1]
    vtu = meshio.read(run / "review_seq" / last["vtu"])
    assert (vtu.cell_data["det_F"][0] > 0).all()
    assert last["t_s"] == tr.t[-1]
    assert audit["mass_budget_passed"] and all(s["max_particle_change_kg"] == 0 for s in audit["stages"])
    report_path = work/"slide/fluid_mass.json"
    budget = read_json(report_path)
    save_json(report_path, dict(budget, final_kg=budget["final_kg"]*.5))
    assert not adapters(paths)["sphipc_cpu"].run_audit(run/"case_bundle",work,run)["passed"]
    table = run/"metrics.csv"
    original = table.read_bytes()
    frame = Trajectory.frame
    def failed_replay(self, i):
        if i == 1:
            assert table.read_bytes() == original
            raise RuntimeError("Interrupted measurement")
        return frame(self, i)
    monkeypatch.setattr(Trajectory, "frame", failed_replay)
    with pytest.raises(RuntimeError, match="Interrupted measurement"):
        measure(run)
    assert table.read_bytes() == original and read_json(run/"summary.json") == summary


def test_preflight_blocks_initial_penetration(tmp_path):
    paths = Paths()
    native = adapters(paths)["sphipc_cpu"]
    if not native.exe.is_file():
        pytest.skip("Native health binary unavailable")
    spec = description(paths, "smoke_drop")
    spec["fluid"][0]["center"][1] -= .002
    bundle = write_bundle(tmp_path / "bad", *construct(paths, spec, "wet", "base"))
    assert main(["run", str(bundle), "--solver", "sphipc_cpu", "--runs-root", str(tmp_path / "runs")]) == 1
    meta, = tmp_path.rglob("run_meta.json")
    assert read_json(meta)["failure_phase"] == "preflight"
    preflight, = tmp_path.rglob("preflight.json")
    assert not read_json(preflight)["passed"]
    assert not list(tmp_path.rglob("solver_command.json"))


def test_failed_second_stage_retains_first_stage_and_reports_partial_window(tmp_path, monkeypatch):
    paths = Paths()
    native = adapters(paths)["sphipc_cpu"]
    if not native.exe.is_file():
        pytest.skip("Native CPU binary unavailable")
    command = type(native).command
    def interrupted(self, job, name, *args, **kwargs):
        if name == "solver" and job.name == "slide":
            raise TimeoutError("Simulated interruption after first checkpoint")
        return command(self, job, name, *args, **kwargs)
    monkeypatch.setattr(type(native), "command", interrupted)
    assert main(["run", "smoke_drop", "--solver", "sphipc_cpu", "--runs-root", str(tmp_path)]) == 1
    summary_path, = tmp_path.rglob("summary.json")
    summary = read_json(summary_path)
    assert summary["status"] == "partial" and summary["completed_ratio"] == pytest.approx(.4)
    assert summary["final_time_s"] == pytest.approx(.001)
    cost = read_json(summary_path.parent / "cost.json")
    assert cost["outer_frames"] == 4
    assert (summary_path.parent / "native_raw/approach/final_state/state_4/x.bin").is_file()
    run = summary_path.parent
    assert main(["preview", str(run)]) == 0
    prefix = run/"accepted_prefix"
    partial = read_json(prefix/"summary.json")
    assert partial["status"] == "partial" and partial["final_time_s"] == pytest.approx(.001)
    assert not read_json(prefix/"audit.json")["full_window"]
    playback = read_json(run/"preview/playback.json")
    assert playback["time_s"][-1] == pytest.approx(.001)
    assert playback["status"] == "partial" and playback["target_time_s"] == pytest.approx(.0025)
    assert read_json(summary_path) == summary
