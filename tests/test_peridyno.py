"""The CUDA integration check is opt-in. All IR and format tests run without CUDA."""
from importlib.metadata import EntryPoint
import os
from pathlib import Path

import numpy as np
import pytest

from sphbench import adapters
from sphbench.io import Paths, read_json, save_json
from sphbench.ir import build, load_arrays, validate
from sphbench.trajectory import Trajectory

try:
    import tomllib
except ImportError:
    import tomli as tomllib


PLUGIN = Path(__file__).resolve().parents[1] / "plugins/peridyno"


@pytest.fixture
def adapter(monkeypatch):
    monkeypatch.syspath_prepend(str(PLUGIN))
    with (PLUGIN / "pyproject.toml").open("rb") as f:
        entries = tomllib.load(f)["project"]["entry-points"]["sphbench.adapters"]
    monkeypatch.setattr(adapters, "entry_points", lambda group: [EntryPoint(k, v, group) for k, v in entries.items()])
    monkeypatch.setenv("SPHBENCH_PERIDYNO_PROFILE", str(PLUGIN / "profiles/cube_gamma6.json"))
    return adapters.adapters(Paths())["peridyno_liu26"]


def test_peridyno_runtime_and_bounds(adapter, tmp_path):
    adapter.exe = tmp_path / "missing"
    with pytest.raises(RuntimeError, match="SPHBENCH_PERIDYNO_BIN"):
        adapter.check_available()
    assert not adapter.capabilities()["native_audit"]
    wall = build(Paths(), "g1_sessile_drop", None, "base", tmp_path/"wall")
    with pytest.raises(ValueError, match="free-fluid"):
        adapter.prepare_input(wall, tmp_path/"work")
    mismatched = build(Paths(), "g1_cube_to_sphere", "high_viscosity", "base", tmp_path/"mismatch")
    with pytest.raises(ValueError, match="material pairing"):
        adapter.prepare_input(mismatched, tmp_path/"work")
    adapter.profile = tmp_path / "absent.json"
    with pytest.raises(ValueError, match="SPHBENCH_PERIDYNO_PROFILE"):
        adapter.prepare_input(mismatched, tmp_path/"work")


@pytest.mark.parametrize("arm, gamma", [("standard", 6.), ("no_surface_tension", 0.)])
def test_peridyno_immutable_bundle_and_mapping(adapter, tmp_path, arm, gamma):
    bundle = build(Paths(), "g1_cube_to_sphere", arm, "base", tmp_path/"bundle")
    m = validate(bundle)
    a = load_arrays(bundle, m)
    work = tmp_path/"work"
    adapter.prepare_input(bundle, work)
    assert validate(bundle) == m
    mapping = read_json(work/"parameter_mapping.json")
    assert mapping["native"]["gamma"] == gamma
    assert mapping["hashes"] == m["hashes"]
    assert mapping["native"]["steps"] == 144
    assert mapping["native"]["dx"] == pytest.approx(.008)
    assert mapping["native_mass_kg"] == pytest.approx(a["mass"][0], rel=1e-10)
    initial = np.fromfile(work/"initial.bin", dtype="<f4").reshape(2, -1, 3)
    np.testing.assert_allclose(initial[0]*.05, a["x_initial"], atol=3e-10)


def test_peridyno_explicit_case_profile_stream_and_partial(adapter, tmp_path):
    bundle = build(Paths(), "g1_cube_to_sphere", None, "base", tmp_path/"case", window_s=.0005)
    m = validate(bundle)
    profile = dict(read_json(adapter.profile), time_s=.5, gamma=34.)
    m["external_baselines"] = {"peridyno": {adapter.solver_id: profile}}
    save_json(bundle/"case.json", m)
    work = tmp_path/"work"
    adapter.prepare_input(bundle, work)
    native = read_json(work/"parameter_mapping.json")["native"]
    assert native["dt"] == .0005 and native["gamma"] == 34.
    n = native["particles"]
    data = np.ones((3, 7*n), "<f4")
    data[:, 6*n:] = 984.
    data[:2].tofile(work/"frames.bin")
    assert adapter.last_accepted_time(bundle, work, tmp_path) == .00025
    with pytest.raises(ValueError, match="Incomplete"):
        adapter.export_standard_trajectory(bundle, work, tmp_path)
    data.tofile(work/"frames.bin")
    adapter.export_standard_trajectory(bundle, work, tmp_path)
    tr = Trajectory(tmp_path/"standard_trajectory")
    np.testing.assert_array_equal(tr.t, [0, .00025, .0005])
    np.testing.assert_allclose(tr.frame(2).rho, 984.)
    np.testing.assert_allclose(tr.frame(2).v, .1)
    np.testing.assert_allclose(tr.frame(2).x, .05)


@pytest.mark.skipif(not os.getenv("SPHBENCH_PERIDYNO_BIN"), reason="optional PeriDyno CUDA binary")
def test_peridyno_cuda_smoke(adapter, tmp_path):
    from sphbench.runner import execute
    bundle = build(Paths(), "g1_cube_to_sphere", None, "base", tmp_path/"case", window_s=.0005)
    run = execute(Paths(), bundle, adapter.solver_id, tmp_path, preview=False, timeout_s=30)
    summary = read_json(run/"summary.json")
    assert summary["status"] == "completed" and summary["outer_frames"] == 2
    assert summary["active_liquid_mass_drift_rel"] == 0 and summary["geometry_audit_passed"] is None
    assert summary["final_core_minus_rim_pressure_Pa"] is None
    assert summary["final_central_virial_pressure_Pa"] is None
    assert summary["final_laplace_pressure_Pa"] is None
    assert summary["final_sphericity"] > .80
    tr = Trajectory(run/"standard_trajectory")
    assert np.ptp(tr.frame(2).rho) > 0 and np.linalg.norm(tr.frame(2).v) > 0
    np.testing.assert_allclose(tr.frame(0).x, tr.data["x_ref"], atol=3e-10)
