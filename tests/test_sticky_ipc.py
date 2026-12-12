import os
from importlib.metadata import EntryPoint
from pathlib import Path
import subprocess

import numpy as np
import pytest

from sphbench import adapters as registry
from sphbench.io import Paths, read_json
from sphbench.ir import build, load_arrays, validate, write_bundle
from sphbench.runner import execute

try:
    import tomllib
except ImportError:
    import tomli as tomllib


@pytest.fixture
def sticky(monkeypatch):
    package = Path(__file__).resolve().parents[1]/"plugins"/"sticky_ipc"
    monkeypatch.syspath_prepend(str(package))
    with (package/"pyproject.toml").open("rb") as f:
        providers = tomllib.load(f)["project"]["entry-points"]

    def entries(group, name=None):
        return [EntryPoint(k, v, group) for k, v in providers.get(group, {}).items() if name in (None, k)]

    monkeypatch.setattr(registry, "entry_points", entries)
    monkeypatch.setattr("sphbench.probes.entry_points", entries)
    return registry.adapters(Paths())["sticky_ipc"]


@pytest.fixture
def dry(tmp_path):
    bundle = build(Paths(), "g3_wet_soft_balls_collision", "dry", "base", tmp_path/"dry", .001)
    meta = validate(bundle)
    a = load_arrays(bundle, meta)
    meta["external_baselines"] = dict(ipctk=dict(sticky_ipc=dict(eps_c=.05, dhat_p=.00012, dhat_a=.00024)))
    meta["probes"] = dict(sticky_balls=meta["probes"]["ball_collision"])
    return meta, a


def test_sticky_registry_and_preparation(sticky, dry, tmp_path):
    caps = sticky.capabilities()
    assert caps["normal_adhesion"] and caps["elastic"] and not caps["fluid"] and not caps["wetting"]
    sticky.python = tmp_path/"missing"
    with pytest.raises(RuntimeError, match="SPHBENCH_STICKY_PYTHON"):
        sticky.check_available()
    sticky.replay.exe = tmp_path/"missing"
    assert not sticky.capabilities()["continuous_ccd"]
    m, a = dry
    bundle = write_bundle(tmp_path/"input", m, a)
    work = tmp_path/"native"
    sticky.prepare_input(bundle, work)
    assert read_json(work/"parameter_mapping.json")["solids_sha256"] == m["hashes"]["solids_sha256"]
    driver = read_json(work/"driver.json")
    assert driver["Y"] == 3200. and "kappa" not in driver
    assert driver["half_gap_pressure_Pa"] == pytest.approx(3200./(2*1.38))
    assert driver["barrier_stiffness_Pa"] == pytest.approx(3200./(2*1.38*4.32944154168))
    with np.load(work/"initial.npz") as data:
        for name in a:
            np.testing.assert_array_equal(data[name], a[name])


@pytest.mark.parametrize("fault", ["missing", "radius", "wet", "tangential", "friction", "load"])
def test_sticky_rejects_unsupported_input(sticky, dry, tmp_path, fault):
    m, a = dry
    opts = m["external_baselines"]["ipctk"]["sticky_ipc"]
    if fault == "missing":
        m.pop("external_baselines")
    elif fault == "radius":
        opts["dhat_a"] = opts["dhat_p"]
    elif fault == "tangential":
        opts["mu_a"] = .1
    elif fault == "friction":
        m["physics"]["friction"] = .2
    elif fault == "load":
        m["stages"][0]["applied_loads"] = [dict(body="left")]
    if fault == "wet":
        bundle = build(Paths(), "g3_wet_soft_balls_collision", "thin_liquid", "base", tmp_path/"wet", .001)
    else:
        bundle = write_bundle(tmp_path/"input", m, a)
    with pytest.raises(ValueError, match="dry|eps_c"):
        sticky.prepare_input(bundle, tmp_path/"work")


@pytest.mark.parametrize("fault", ["missing", "order", "velocity", "time", None])
def test_sticky_frame_validation(sticky, dry, tmp_path, fault):
    from sphbench_sticky.adapter import frames
    folder = tmp_path/"frames"
    folder.mkdir()
    m, a = dry
    for i in range(4 if fault == "missing" else 5):
        t = i*.00025
        v = a["v_initial"].copy()
        x = a["x_initial"]+t*v
        if fault == "order" and not i:
            x = x[::-1]
        if fault == "velocity" and i == 2:
            v *= -1
        if fault == "time" and i == 4:
            t *= 2
        np.savez(folder/f"frame_{i:08d}.npz", x=x, v=v, t_s=t, outer=True)
    seq = frames(tmp_path, m["stages"][0], a)
    if fault:
        with pytest.raises(ValueError):
            list(seq)
    else:
        assert len(list(seq)) == 5 and sticky.last_accepted_time(None, tmp_path, None) == .001


def test_sticky_bisected_frame_keeps_the_outer_clock(sticky, dry, tmp_path):
    from sphbench_sticky.adapter import frames
    folder = tmp_path/"frames"
    folder.mkdir()
    m, a = dry
    for i, t in enumerate([0., .00025, .000375, .0005, .00075, .001]):
        np.savez(folder/f"frame_{i:08d}.npz", x=a["x_initial"]+t*a["v_initial"],
                 v=a["v_initial"], t_s=t, outer=i != 2)
    seq = list(frames(tmp_path, m["stages"][0], a))
    assert [frame.t_s for frame in seq if frame.outer] == [0., .00025, .0005, .00075, .001]
    assert len(seq) == 6


def test_external_range_does_not_change_material_barrier(sticky, rebound_scripts, tmp_path):
    import sweep
    from match import sticky_settings
    _, bundles = sweep.prepare(Paths(), tmp_path, "standard", [0., .064], .018, False,
                               range_factor=4, newton_tol=.01, between_bodies=True, adhesion_set="ipc")
    for arm, bundle in bundles.items():
        sticky.prepare_input(bundle, tmp_path/arm)
        driver = read_json(tmp_path/arm/"driver.json")
        case = validate(bundle)
        opts = sticky_settings(case, driver)
        assert driver["dhat"] == case["physics"]["dhat"] == pytest.approx(.0000645)
        assert opts["dhat_a_m"] == pytest.approx(.000516)
        assert opts["adhesion_set"] == "ipc" and opts["between_bodies"] and opts["newton_tol"] == .01
        with pytest.raises(ValueError, match="Unmatched"):
            sticky_settings(case, dict(driver, between_bodies=False))
    with pytest.raises(ValueError, match="positive range"):
        sweep.prepare(Paths(), tmp_path, "standard", [.2], .018, False, range_factor=0)


@pytest.mark.skipif(not os.getenv("SPHBENCH_STICKY_PYTHON"), reason="optional IPC Toolkit worker")
def test_sticky_runtime(sticky, dry, tmp_path):
    from sphbench_sticky.adapter import WORKER
    bundle = write_bundle(tmp_path/"input", *dry)
    run = execute(Paths(), bundle, "sticky_ipc", tmp_path, preview=False, timeout_s=60)
    summary = read_json(run/"summary.json")
    assert summary["status"] == "completed" and summary["outer_frames"] == 4
    assert summary["final_bridge_mass_kg"] is None and summary["fluid_solid_ccd_hits"] is None
    assert summary["final_relative_velocity_m_s"] == pytest.approx(-1.5)
    if sticky.capabilities()["continuous_ccd"]:
        assert summary["solid_solid_ccd_hits"] == summary["tet_inversion_failures"] == 0
    # The isolated worker has no benchmark packages. Exercise its analytic F tangent and
    # IPC's squared-distance normal pressure at Fang et al.'s prescribed d_p.
    subprocess.run([sticky.python, "-I", "-c", """
import runpy, sys
import numpy as np
worker = runpy.run_path(sys.argv[1])
ipc = worker["ipc"]
import json
data = np.load(sys.argv[2])
with open(sys.argv[3]) as f:
    config = json.load(f)
stepper = worker["Stepper"](data, dict(config, between_bodies=True, adhesion_set="ipc"))
x0 = data["x_initial"]
stepper.check_chord(x0, x0)
# Both endpoint meshes are valid. Swapping their centers crosses the two surfaces.
try:
    stepper.check_chord(x0, x0+0.012*data["v_initial"])
except worker["RejectedStep"] as err:
    assert "CCD" in str(err)
else:
    raise AssertionError("Accepted an intersecting time chord")
elastic = worker["Elastic"](np.load(sys.argv[2]))
a = np.eye(3)[None, :, :]
assert not worker["positive_segment"](a, a*np.array([-1,-1,1]))
x = np.load(sys.argv[2])["x_ref"]*np.array([.89, 1.12, 1.03])
d = np.random.default_rng(42).normal(size=x.shape)
h = 1e-9
_, g, H = elastic.evaluate(x, True)
plus, gp, _ = elastic.evaluate(x+h*d, True)
minus, gm, _ = elastic.evaluate(x-h*d, True)
np.testing.assert_allclose((plus-minus)/(2*h), g@d.ravel(), rtol=1e-7)
np.testing.assert_allclose((gp-gm)/(2*h), H@d.ravel(), rtol=1e-6, atol=1e-7)
potential = ipc.NormalAdhesionPotential(.00012,.00024,3200,.05)
pair = ipc.VertexVertexNormalCollision(0,1)
nodes = np.array([0.,0.,0.,.00012,0.,0.])
np.testing.assert_allclose(potential.gradient(pair,nodes), [-160,0,0,160,0,0])
assert potential(pair,nodes*2) == 0.
""", str(WORKER), str(run/"native_raw/initial.npz"), str(run/"native_raw/driver.json")], check=True, timeout=30)


@pytest.fixture
def rebound_scripts(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"/"sticky_ipc"))
    import rebound
    return rebound


def test_calibration_excludes_controls_and_failed_audits(rebound_scripts):
    import calibrate
    row = dict(adhesion_set="ipc", eps_c=.064, dhat_a_m=.000516, status="completed",
               newton_tol=.01, speed_m_s=.428, distance_error=-.01, speed_error=.007, free=False)
    exact = dict(row, speed_error=0.)
    bad = [dict(exact, **item) for item in (dict(eps_c=0.), dict(status="failed"), dict(status="partial"),
           dict(distance_error=-.051), dict(newton_tol=.005), dict(speed_m_s=-.01))]
    with pytest.raises(ValueError, match="No opening"):
        calibrate.choose(bad)
    # A candidate still in range is eligible. A better late speed cannot affect the ranking.
    assert calibrate.choose([*bad, row, dict(row, free=True, speed_error=.02, v60_m_s=.24)]) is row


def test_strip_match_uses_only_retuned_16ms_gaps(rebound_scripts):
    import strips
    def sample(solver, arm, gap, override=None):
        values = np.ones(51)
        values[40] = gap
        return (dict(solver=solver, arm=arm, eps_c=.1, dhat_a_m=.00258, override_eps_c=override,
                     worker_sha256="worker", executable_sha256="exe",
                     hashes=dict(solids_sha256="mesh", initial_liquid_sha256="bridge")), None, values)
    controls = [sample("cps_xie23", "no_surface_tension", 2.4), sample("sphipc_cuda", "no_surface_tension", 2.4),
                sample("sphipc_cuda", "hydrophilic", .1), sample("sticky_ipc", "dry", .1)]
    a, b = sample("sticky_ipc", "dry", .101, .1), sample("sticky_ipc", "dry", .11, .2)
    a[2][-1] = 3.
    assert strips.select(controls+[a, b])[1] is a
    a[0]["hashes"]["solids_sha256"] = "different"
    with pytest.raises(ValueError, match="meshes"):
        strips.select(controls+[a, b])


def test_demo_clocks_and_fit_cut(rebound_scripts):
    from demo_render import frames
    assert frames("impact")[-1] == frames("coast")[0] == 90
    assert frames("coast")[-1] == 300
    assert frames("strip")[40] == 40
    assert 204 in frames("bridge") and frames("bridge")[-1] == 540


def test_rebound_selection_uses_only_the_fit_window(rebound_scripts):
    r = rebound_scripts
    def track(arm, eps=None):
        wet = eps is None and arm != "dry"
        info = dict(label=arm, arm=arm, solver="sphipc_cuda" if eps is None else "sticky_ipc",
                    executable_sha256="exe", worker_sha256="worker", dhat_a_m=.000129,
                    hashes=dict(solids_sha256="P1", initial_liquid_sha256="film" if wet else ""),
                    fluid_solid_ccd_hits=0 if wet else None, eps_c=eps)
        values = np.zeros((6, 4))
        values[:, 0] = [0., .006, .009, .012, .018, .060]
        return r.Track(info, None, values, None, .001, None, None)

    tracks = [track(a) for a in r.NATIVE]+[track("zero", 0), track("a", .1), track("b", .2)]
    # The zero control matches exactly. Of the two eligible strengths only a
    # matches the first rebound, but b is much closer on the held-out interval.
    tracks[-2].values[-2:, 2] = 10.
    tracks[-1].values[2, 2] = .01
    assert r.select(tracks)[-1].arm == "a"
    with pytest.raises(ValueError, match="zero control"):
        r.select(tracks[:4]+tracks[-2:])
    with pytest.raises(ValueError, match="clock"):
        tracks[0].values[1, 0] = .005
        r.select(tracks)
    tracks[0].values[1, 0] = .006
    tracks[2].info["hashes"]["initial_liquid_sha256"] = "different"
    with pytest.raises(ValueError, match="liquid"):
        r.select(tracks)


def test_rebound_gap_and_impulse_include_bisections(rebound_scripts):
    from types import SimpleNamespace
    r = rebound_scripts
    tr = SimpleNamespace(outer=np.array([0, 1, 3]), t=np.array([0., .018, .020, .060]))
    values = np.array([[0., 0., -1., 0.], [.018, .01, .5, 0.], [.060, .02, .1, 0.]])
    track = r.Track({}, tr, values, np.array([.001, .002, .0001, .003]), .001,
                    np.array([np.nan, 1., .02, .004]), np.array([0, 1, 1, 1]))
    result = r.interval(track, *r.LATE)
    assert result["min_gap_mm"] == pytest.approx(.1)
    assert result["wall_uNs"] == pytest.approx(200.)
    assert result["momentum_uNs"] == pytest.approx(200.)
    with pytest.raises(ValueError, match="outer frame"):
        r.interval(track, .018, .150)
