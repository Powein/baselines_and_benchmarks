from importlib.metadata import EntryPoint
import sys
from pathlib import Path

import numpy as np
import psutil
import pytest

from sphbench import adapters as registry
from sphbench.cases import catalog
from sphbench.io import Paths, read_json, save_json, sha256
from sphbench.ir import build, load_arrays, validate, verify_controls

try:
    import tomllib
except ImportError:
    import tomli as tomllib


@pytest.fixture
def plugins(monkeypatch):
    # Exercise the optional distribution's actual entry point declarations, also on core-only installs.
    package = Path(__file__).resolve().parents[1]/"plugins"/"splishsplash"
    monkeypatch.syspath_prepend(str(package))
    with (package/"pyproject.toml").open("rb") as f:
        entries = tomllib.load(f)["project"]["entry-points"]["sphbench.adapters"]
    monkeypatch.setattr(registry, "entry_points", lambda group: [EntryPoint(k, v, group) for k, v in entries.items()])
    return registry.adapters(Paths())


def test_optional_entry_points_and_missing_runtime(plugins, monkeypatch, tmp_path):
    for name, method_id in (("jeske23", 4), ("akinci13", 2)):
        adapter = plugins[name]
        assert adapter.method_id == method_id and adapter.solver_id == name
        assert adapter.capabilities()["emitter_outflow"] and not adapter.capabilities()["native_audit"]
        monkeypatch.setattr(adapter, "python", tmp_path/"missing-python")
        with pytest.raises(RuntimeError, match="SPHBENCH_SPLISHSPLASH_PYTHON"):
            adapter.check_available()
    assert "sphipc_cuda" in plugins


def test_memory_and_timeout_include_the_solver_child(plugins, monkeypatch, tmp_path):
    from sphbench_splash import adapter as module

    launcher = tmp_path/"launch.py"
    child = tmp_path/"child.py"
    child.write_text("import os, time\nfrom pathlib import Path\n"
                     "buf = bytearray(48 * 1024**2)\nbuf[::4096] = b'x' * (len(buf)//4096)\n"
                     "Path('child.pid').write_text(str(os.getpid()))\ntime.sleep(30)\n")
    launcher.write_text("import subprocess, sys\nsubprocess.run([sys.executable, 'child.py'])\n")
    monkeypatch.setattr(module, "WORKER", launcher)
    adapter = plugins["jeske23"]
    monkeypatch.setattr(adapter, "python", sys.executable)
    with pytest.raises(TimeoutError):
        adapter.run(None, tmp_path, tmp_path, timeout_s=2)
    cost = read_json(tmp_path/"cost.json")
    assert cost["peak_ram_mib"] > 48 and cost["exit_code"] != 0
    pid = int((tmp_path/"child.pid").read_text())
    assert not psutil.pid_exists(pid) or psutil.Process(pid).status() == psutil.STATUS_ZOMBIE


def test_pinned_references_and_immutable_preparation(plugins, tmp_path):
    paths = Paths()
    assert not any("JWL" in name for name in catalog(paths))
    assert {sha256(p) for p in (paths.root/"cases/external_refs/jeske23").glob("*.json")} == {
        "ffc78de5e02d6287f52cd0752a40f8097a0022e50ca8bbc9772d5182cc348710",
        "23f91d17b706bc4600fba8e47ef51aa7121f62ecd025103e804536389a0bec72",
        "927a5b7f8e90b145c9974576a449bd0517bf670c73c7209f402c641f50b518c7"}
    bundle = build(paths, "jeske_covered_sphere", "weak", "base", tmp_path/"case")
    before = validate(bundle)
    for name in ("jeske23", "akinci13"):
        work = tmp_path/name
        adapter = plugins[name]
        adapter.prepare_input(bundle, work)
        scene = read_json(work/"scene.json")
        material = scene["Materials"][0]
        assert material["surfaceTensionMethod"] == adapter.method_id
        assert material[adapter.method_name]["surfaceTensionBoundary"] == 0
        assert len(scene["Emitters"]) == 1
        assert {b["geometryFile"] for b in scene["RigidBodies"]} == {"port1.obj", "sphere.obj"}
        assert all((work/b["geometryFile"]).is_file() for b in scene["RigidBodies"])
    assert validate(bundle) == before


@pytest.mark.parametrize("broken", [None, "clock", "duplicate", "missing", "source"])
def test_native_particle_sort_recycle_clock_and_activity(plugins, tmp_path, broken):
    from sphbench_splash.frames import standard_frames

    w = tmp_path
    (w/"frames").mkdir()
    np.save(w/"initial_slots.npy", np.array([], dtype=int))
    save_json(w/"driver.json", dict(length_m=.04, time_s=.2, outer_dt_s=.01, outer_steps=3,
                                    ir_pools=[[0, 2], [2, 2]]))
    case = dict(counts={"liquid_slots": 4}, outflows=[dict(min=[-1]*3, max=[1]*3)])
    arrays = dict(x_initial=np.zeros((5, 3)))
    arrays["x_initial"][4] = [.1, .2, .3]
    rows = [([], [], [], []), ([0, 1], [0, 1], [0, 0], [1, 2]),
            ([1, 0], [1, 0], [0, 0], [3, 99]), ([0, 1], [2, 1], [1, 0], [4, 5])]
    for i, (ids, serials, sources, pos) in enumerate(rows):
        if i == 3 and broken == "missing":
            break
        if i == 3 and broken == "duplicate":
            ids[1] = ids[0]
        if i == 3 and broken == "source":
            sources[1] = 1
        x = np.zeros((len(ids), 3), dtype=np.float32)
        x[:, 0] = pos
        moment = np.float32(.05*i + (.01 if i == 3 and broken == "clock" else 0.))
        np.savez(w/"frames"/f"frame_{i:06d}.npz", native_time=moment, native_id=np.array(ids, int),
                 serial=np.array(serials, int), source=np.array(sources, int), x=x, v=x.copy(),
                 rho=np.full(len(ids), 998.), density_valid=np.full(len(ids), i != 3, dtype=bool))
    if broken:
        with pytest.raises(ValueError):
            list(standard_frames(case, arrays, w))
        return
    _, first, second, last = standard_frames(case, arrays, w)
    np.testing.assert_array_equal(first.active_fluid, [1, 1, 0, 0])
    np.testing.assert_array_equal(second.active_fluid, [0, 1, 0, 0])
    np.testing.assert_array_equal(last.active_fluid, [0, 1, 1, 0])
    np.testing.assert_array_equal(last.born_fluid, [0, 0, 1, 0])
    np.testing.assert_allclose(last.x[[1, 2], 0], [.2, .16])
    np.testing.assert_allclose(last.v[[1, 2], 0], [1., .8])
    np.testing.assert_allclose(last.x[4], [.1, .2, .3])
    assert last.t_s == .03 and np.isnan(last.rho).all()


def test_paper_bell_has_two_opposed_jets_and_chain_a_right_angle(tmp_path):
    for name, angle in (("jeske_water_bell", 180.), ("jeske_fluid_chain", 90.)):
        bundle = build(Paths(), name, "reference", "base", tmp_path/name)
        case = validate(bundle)
        a, b = case["emitters"]
        assert np.dot(a["normal"], b["normal"]) == pytest.approx(np.cos(np.deg2rad(angle)), abs=1e-7)
        assert [g["name"] for g in case["groups"] if g["kind"] == "wall"] == ["port1", "port2"]
        arrays = load_arrays(bundle, case)
        assert not arrays["active_initial"].any()


@pytest.mark.parametrize("resolution", ["base", "standard"])
@pytest.mark.parametrize(("arm", "match_flux"), [("balanced", False), ("momentum_g18_nu050", True)])
def test_bell_head_balance_and_emitter_capacity(plugins, tmp_path, arm, match_flux, resolution):
    bundle = build(Paths(), "jeske_water_bell", arm, resolution, tmp_path/"case")
    case = validate(bundle)
    top, bottom = case["emitters"]
    u, v = -top["velocity"][1], bottom["velocity"][1]
    head = abs(case["physics"]["gravity"])*(top["origin"][1]-bottom["origin"][1])
    mids = np.sqrt([u*u+head, v*v-head])
    if match_flux:
        mids *= [u, v]
    assert mids[0] == pytest.approx(mids[1])
    assert u+v == pytest.approx(1.5)
    for emitter, speed in zip((top, bottom), (u, v)):
        dx = emitter["spacing"]
        radius = emitter["p1"]
        grid = np.arange(-int(radius/dx), int(radius/dx)+1)*dx
        layer = np.sum(np.hypot(grid[:, None], grid) <= radius)
        assert emitter["slot_count"] >= layer*np.ceil(emitter["t_end"]*speed/dx)
    target = tmp_path/"splash"
    plugins["jeske23"].prepare_input(bundle, target)
    scene = read_json(target/"scene.json")
    scale = case["external_baselines"]["splishsplash"]
    np.testing.assert_allclose([e["velocity"]*scale["length_m"]/scale["time_s"] for e in scene["Emitters"]], [u, v])


@pytest.mark.parametrize(("name", "duration"), [("jeske_covered_sphere", .9), ("jeske_water_bell", .24)])
def test_long_window_materials_share_the_entire_inlet_and_clock(tmp_path, name, duration):
    cases = [validate(build(Paths(), name, arm, "base", tmp_path/arm)) for arm in ("long_high", "long_low")]
    high, low = cases
    for field in ("hashes", "emitters", "outflows", "visualization", "stages"):
        assert high[field] == low[field]
    assert high["stages"][0]["duration_s"] == high["outflows"][0]["t_end"] == duration
    assert high["visualization"]["keyframe_times_s"][-1] == duration
    assert high["visualization"]["bounds_m"] == [high["outflows"][0][k] for k in ("min", "max")]
    for e in high["emitters"]:
        dx, radius = e["spacing"], e["p1"]
        sites = np.arange(-int(radius/dx), int(radius/dx)+1)*dx
        disk = np.count_nonzero(np.hypot(sites[:, None], sites) <= radius)
        assert e["t_end"] == duration
        assert e["slot_count"] >= disk*np.ceil(duration*np.linalg.norm(e["velocity"])/dx)
    if name == "jeske_water_bell":
        assert high["outflows"][0]["min"] == [-.06, -.12, -.06]
        assert all(e["clearance"] == pytest.approx(.4*e["spacing"]) for e in high["emitters"])
    assert high["physics"]["nu"] > low["physics"]["nu"] == 1e-6
    assert low["external_baselines"]["splishsplash"]["jeske23"]["surfaceTensionViscosity"] == 0


@pytest.mark.parametrize("solver", ["sphipc_cuda", "jeske23"])
def test_radius_matched_bell_varies_one_material_coefficient(tmp_path, solver):
    scene = "jeske_water_bell"
    settings = read_json(Paths().root/"docs/reports/jeske23_long_window/data/controls.json")[scene]
    arms = [settings["matrix"][level][solver] for level in ("high", "low")]
    bundles = [build(Paths(), scene, arm, "base", tmp_path/arm) for arm in arms]
    field = "physics.nu" if solver == "sphipc_cuda" else "external_baselines.splishsplash.jeske23.surfaceTensionViscosity"
    check = verify_controls(bundles, arms[0], [field], ("solids_sha256", "initial_liquid_sha256"))
    assert check["differences"][arms[1]] == [field]
    high, low = map(validate, bundles)
    if solver == "sphipc_cuda":
        assert high["physics"]["surface_tension"] == low["physics"]["surface_tension"] == .22
        assert (high["physics"]["nu"], low["physics"]["nu"]) == (1e-4, 1e-6)
    else:
        hi, lo = (c["external_baselines"]["splishsplash"]["jeske23"] for c in (high, low))
        assert hi["surfaceTension"] == lo["surfaceTension"] == 12000
        np.testing.assert_allclose([hi["surfaceTensionViscosity"], lo["surfaceTensionViscosity"]], [.05, .005])


def test_disk_lattice_preserves_in_plane_rotation(plugins):
    from scipy.spatial.transform import Rotation
    from sphbench_splash.adapter import disk_emitter

    tangent = [0., 2**-.5, 2**-.5]
    disk = disk_emitter(dict(normal=[2., 0., 0.], tangent=[1., 2., 2.], velocity=[1., 0., 0.], shape="disk",
                             p1=2.5, spacing=1., origin=[0., 0., 0.], t_start=0., t_end=1.), 1., 1., 1.)
    rot = Rotation.from_rotvec(np.asarray(disk["rotationAxis"])*disk["rotationAngle"])
    np.testing.assert_allclose(rot.apply([0., 1., 0.]), tangent)
