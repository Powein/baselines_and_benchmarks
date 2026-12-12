"""The bridge contract is testable without installing the optional solver."""
from importlib.metadata import EntryPoint
from pathlib import Path

import numpy as np
import pytest

from sphbench import adapters as registry
from sphbench.io import Paths, csv_rows, read_json, save_json
from sphbench.ir import build, load_arrays, validate
from sphbench.probes import load_probes
from sphbench.runner import execute
from sphbench.trajectory import Frame, Trajectory, write_trajectory

try:
    import tomllib
except ImportError:
    import tomli as tomllib


@pytest.fixture
def plugins(monkeypatch):
    package = Path(__file__).resolve().parents[1] / "plugins/cps"
    monkeypatch.syspath_prepend(str(package))
    with (package / "pyproject.toml").open("rb") as f:
        entries = tomllib.load(f)["project"]["entry-points"]["sphbench.adapters"]
    monkeypatch.setattr(registry, "entry_points", lambda group: [EntryPoint(k, v, group) for k, v in entries.items()])
    return registry.adapters(Paths())


def test_cps_registration_and_path_error(plugins, monkeypatch, tmp_path):
    adapter = plugins["cps_xie23"]
    assert not adapter.capabilities()["wetting"] and adapter.capabilities()["independent_geometry_replay"]
    monkeypatch.setattr(adapter.driver, "exe", tmp_path / "missing")
    with pytest.raises(FileNotFoundError, match="SPHBENCH_CPS_BIN"):
        adapter.check_available()


@pytest.mark.parametrize("name,project,adaptive,solver", [
    ("cps_xie23", False, False, "tscp"), ("cps_xie23_cfl", False, True, "tscp"),
    ("cps_xie23_psd", True, False, "tscp"), ("cps_joint_control", False, False, "joint")])
def test_cps_mapping_preserves_ir(name, project, adaptive, solver, plugins, tmp_path, monkeypatch):
    bundle = build(Paths(), "smoke_drop", "no_tension", "base", tmp_path/"bundle", .001)
    before = validate(bundle)
    adapter = plugins[name]
    monkeypatch.setattr(adapter.reader, "prepare_input", lambda *args: None)
    adapter.prepare_input(bundle, tmp_path)
    mapped = read_json(tmp_path / "parameter_mapping.json")
    p = mapped["native"]
    assert (p["solver"], p["proxy_project"], p["adaptive_cfl"]) == (solver, project, adaptive)
    assert p["gamma"] == .5 and p["kI"] == before["physics"]["bulk_modulus"]
    assert p["dhat"] == before["physics"]["dhat"] and p["audit_trajectory"]
    assert validate(bundle) == before and mapped["hashes"] == before["hashes"]


@pytest.mark.parametrize("arm,window,reason", [
    ("wet", .001, "surface tension"), ("no_tension", None, "prescribed_supports")])
def test_cps_never_silently_removes_physics(arm, window, reason, plugins, tmp_path):
    bundle = build(Paths(), "smoke_drop", arm, "base", tmp_path/"bundle", window)
    with pytest.raises(ValueError, match=reason):
        plugins["cps_xie23"].prepare_input(bundle, tmp_path)
    assert not (tmp_path / "parameter_mapping.json").exists()


def test_cps_single_reference_volume(plugins, tmp_path):
    from sphbench.ir import write_bundle
    bundle = build(Paths(), "smoke_drop", "no_tension", "base", tmp_path/"bundle", .001)
    case = validate(bundle)
    a = load_arrays(bundle, case, mmap=False)
    a["mass"][0] *= 2.
    mixed = write_bundle(tmp_path/"mixed", case, a)
    with pytest.raises(ValueError, match="equal particle masses"):
        plugins["cps_xie23"].prepare_input(mixed, tmp_path)


@pytest.mark.parametrize("solver", ["cps_xie23", "cps_xie23_cfl"])
def test_cps_live_accepted_chords(plugins, solver, tmp_path):
    adapter = plugins[solver]
    if not adapter.driver.exe.is_file() or not adapter.reader.exe.is_file():
        pytest.skip("CPS and the independent CPU geometry reader are optional")
    bundle = build(Paths(), "smoke_drop", "no_tension", "base", tmp_path/"bundle", .001)
    run = execute(Paths(), bundle, solver, tmp_path, preview=False)
    tr = Trajectory(run/"standard_trajectory")
    np.testing.assert_allclose(tr.t[tr.outer], np.arange(5)*.00025)
    np.testing.assert_array_equal(tr.frame(0).x, load_arrays(bundle, validate(bundle))["x_initial"])
    assert np.isfinite(tr.data["rho"][1:]).all()
    audit, cost = read_json(run/"audit.json"), read_json(run/"cost.json")
    assert audit["passed"] and audit["mass_budget_passed"]
    assert audit["stages"][0]["accepted_segments"] == cost["accepted_segments"] == len(tr.t)-1
    assert cost["exit_code"] == 0 and cost["outer_frames"] == 4
    assert (len(tr.t) > 5) == adapter.adaptive
    raw = run/"native_raw/approach"
    assert any(int(row["proxy_terms"]) for row in csv_rows(raw/"steps.csv"))
    assert read_json(run/"summary.json")["status"] == "completed"
    from sphbench_cps import check_endpoints
    m = validate(bundle)
    data = np.fromfile(raw/"accepted_rho.f64", "<f8")
    data[-1] = np.nan
    data.tofile(raw/"accepted_rho.f64")
    with pytest.raises(ValueError, match="endpoint density"):
        check_endpoints(raw, m["stages"][0], m["counts"])
    (raw/"final_state/state_4/v.bin").write_bytes(b"")
    with pytest.raises(ValueError, match="checkpoint velocity"):
        check_endpoints(raw, m["stages"][0], m["counts"])
    # An extra position after the last accepted chord must invalidate the replay.
    with (raw/"accepted_x.f64").open("ab") as f:
        f.write(b"x")
    assert not adapter.run_audit(run/"case_bundle", run/"native_raw", run)["passed"]


@pytest.mark.parametrize("solver", ["sphipc_cpu", "cps_xie23", "peridyno_liu26"])
def test_external_cube_does_not_use_joint_pressure(tmp_path, solver):
    bundle = build(Paths(), "g1_cube_to_sphere", None, "base", tmp_path/"bundle")
    case = validate(bundle)
    a = load_arrays(bundle, case)
    rho = np.full(case["counts"]["liquid_slots"], case["physics"]["rho0"] * 1.01)
    tr = Trajectory(write_trajectory(tmp_path/"trajectory", case, a, 1,
                                     [Frame(0., a["x_initial"], rho=rho)], ("rho",)))
    save_json(tmp_path/"run_meta.json", {"solver": solver})
    probe, = load_probes(case, tr, tmp_path)
    values = probe.sample(0, tr.frame(0))
    assert values["sphericity"] > 0
    for field in ("central_virial_pressure_Pa", "core_minus_rim_pressure_Pa", "laplace_pressure_Pa",
                  "hull_surface_energy_J"):
        assert (values[field] is None) == (solver != "sphipc_cpu")
