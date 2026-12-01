import numpy as np
import pytest

from sphbench.adapters import adapters
from sphbench.cases import construct, description
from sphbench.io import Paths, read_json, save_json
from sphbench.ir import build, validate, verify_controls, write_bundle
from sphbench.runner import suite


def test_control_diff_checks_all_metadata_and_bytes(tmp_path):
    paths = Paths()
    left, right = [build(paths, "smoke_drop", arm, "base", tmp_path/arm) for arm in ("wet", "no_tension")]
    field = ["physics.surface_tension"]
    result = verify_controls([left, right], "wet", field)
    assert result["differences"] == {"wet": [], "no_tension": field}
    assert validate(left)["hashes"] == validate(right)["hashes"]
    meta = read_json(right / "case.json")
    meta["visualization"]["bounds_m"][0][0] -= .001
    save_json(right / "case.json", meta)
    with pytest.raises(ValueError, match=r"visualization.bounds_m.0.0"):
        verify_controls([left, right], "wet", field)
    with (right / "input/x_ref.bin").open("r+b") as stream:
        first = stream.read(1)
        stream.seek(0)
        stream.write(bytes([first[0] ^ 1]))
    with pytest.raises(ValueError, match="input.x_ref"):
        verify_controls([left, right], "wet", field)


def test_suite_checks_controls_before_launch(tmp_path, monkeypatch):
    paths = Paths()
    spec = read_json(paths.root / "suites/smoke.json")
    spec["varied_fields"] = ["physics.gravity"]
    def forbidden(*args, **kwargs):
        pytest.fail("Solver launched before controls passed")
    monkeypatch.setattr("sphbench.runner.execute", forbidden)
    with pytest.raises(ValueError, match="surface_tension"):
        suite(paths, spec, tmp_path)
    manifest, = tmp_path.rglob("suite_manifest.json")
    assert read_json(manifest)["status"] == "failed"


def test_failed_solver_remains_in_suite_manifest(tmp_path, monkeypatch):
    from sphbench.runner import RunFailure
    from sphbench.visuals import compare

    monkeypatch.setenv("SPHBENCH_SPHIPC_CPU", str(tmp_path / "missing_binary"))
    p = Paths()
    with pytest.raises(RunFailure, match="availability"):
        suite(p, read_json(p.root / "suites/smoke.json"), tmp_path / "runs")
    manifest, = tmp_path.rglob("suite_manifest.json")
    failed, = read_json(manifest)["runs"]
    assert failed["status"] == "failed"
    assert read_json(manifest.parent / failed["path"] / "run_meta.json")["failure_phase"] == "availability"
    with pytest.raises(ValueError, match="all requested"):
        compare(manifest.parent)


def test_dynamic_pool_declared_and_rejected_before_native_calls(tmp_path):
    paths = Paths()
    source = description(paths, "smoke_drop")
    m, a = construct(paths, source, "wet", "base")
    nf = m["counts"]["liquid_slots"]
    m["emitters"] = [{"id": "inlet"}]
    a["active_initial"] = np.zeros(nf, np.uint8)
    m["counts"]["initial_active_liquid"] = 0
    bundle = write_bundle(tmp_path / "pool", m, a)
    native = adapters(paths)["sphipc_cpu"]
    assert not native.capabilities()["emitter_outflow"]
    with pytest.raises(ValueError, match="emitter_outflow"):
        native.prepare_input(bundle, tmp_path / "native")
    assert not (tmp_path / "native").exists()


def test_refuses_incomplete_stage_and_duplicate_output(tmp_path):
    paths = Paths()
    b = build(paths, "smoke_drop", "wet", "base", tmp_path / "bundle")
    with pytest.raises(FileExistsError):
        build(paths, "smoke_drop", "wet", "base", b)
    meta = read_json(b / "case.json")
    meta["stages"][0]["duration_s"] *= 1.01
    save_json(b / "case.json", meta)
    with pytest.raises(ValueError, match="whole number"):
        validate(b)


def test_rejects_inconsistent_p2_connectivity_before_publishing(tmp_path):
    p = Paths()
    m, a = construct(p, description(p, "smoke_drop"), "wet", "base")
    a["tet10"][0, [4, 5]] = a["tet10"][0, [5, 4]]
    target = tmp_path / "invalid"
    with pytest.raises(ValueError, match="tet10"):
        write_bundle(target, m, a)
    assert not target.exists()


def test_sampling_surface_can_define_fluid_without_a_collision_body():
    p = Paths()
    spec = description(p, "smoke_drop")
    spec["sampling_surfaces"] = spec["solids"]
    spec["solids"] = []
    spec["fluid"] = [dict(name="filled", shape="in_mesh", body="pad", clearance_m=.0001)]
    m, a = construct(p, spec, "wet", "base")
    assert len(a["surface"]) == 0 and len(a["tets"]) == 0
    assert m["counts"]["nodes"] == m["counts"]["liquid_slots"] > 0
