from types import SimpleNamespace

import numpy as np
import pytest

from sphbench.io import Paths, read_json, save_json
from sphbench.ir import build, validate
from sphbench.probes import Probe
from sphbench.probes_group2 import chain_sections, opposed_bell
from sphbench.trajectory import Frame


@pytest.mark.parametrize("resolution", ["base", "standard", "fine"])
@pytest.mark.parametrize(("suite", "duration", "floor"), [
    ("jeske_chain_extended", .216, -.225),
    ("jeske_bell_extended", .336, -.336),
])
def test_both_solvers_share_the_extended_clock_and_domain(tmp_path, resolution, suite, duration, floor):
    paths = Paths()
    config = read_json(paths.root/"suites"/(suite+".json"))
    assert config["arms"] == [config["baseline_arm"]]
    assert set(config["solvers"]) == {"jeske23", "sphipc_cuda"}
    case = validate(build(paths, config["case_id"], config["baseline_arm"], resolution, tmp_path/"bundle"))
    stage, box = case["stages"][0], case["outflows"][0]
    assert stage["duration_s"] == box["t_end"] == duration
    assert box["min"][1] == pytest.approx(floor)
    assert case["visualization"]["bounds_m"] == [box["min"], box["max"]]
    assert case["visualization"]["keyframe_times_s"][-1] == pytest.approx(duration)
    assert case["counts"]["initial_active_liquid"] == 0
    for emitter in case["emitters"]:
        dx, speed = emitter["spacing"], np.linalg.norm(emitter["velocity"])
        assert emitter["t_end"] == duration
        grid = np.arange(-int(emitter["p1"]/dx), int(emitter["p1"]/dx)+1)*dx
        disk = np.count_nonzero(np.hypot(grid[:, None], grid) <= emitter["p1"])
        assert emitter["slot_count"] >= disk*np.ceil(duration*speed/dx)
        if "chain" in suite:
            assert speed*stage["dt_s"] < .5*dx
    if "bell" in suite:
        assert (case["physics"]["surface_tension"], case["physics"]["nu"]) == (.22, 1.e-4)
        material = case["external_baselines"]["splishsplash"]["jeske23"]
        assert material["surfaceTension"] == 12000
        assert material["surfaceTensionViscosity"] == pytest.approx(.05)


def synthetic_probe(fn, points, options):
    n = len(points)
    case = dict(physics={"diameter": 1.}, outflows=[dict(min=[-20., -50., -20.])])
    tr = SimpleNamespace(nf=n, data=dict(mass=np.ones(n), body_id=np.arange(n) % 2,
                                         x_ref=np.vstack((points, [0., -6., 0.]))))
    return Probe(fn, options, case, tr, None), Frame(0., np.asarray(points), active_fluid=np.ones(n, bool))


def test_chain_requires_mixed_alternating_sustained_bands():
    # Each 3-diameter band consists of three rows. A solitary X band is insufficient.
    points = []
    for i, axis in enumerate("zzxzzzxxzz"):
        for j in range(3):
            for offset in range(-5, 6):
                points.append([offset if axis == "x" else 0., -3*i-j-.5, offset if axis == "z" else 0.])
    probe, frame = synthetic_probe(chain_sections, points, {"collision_y_m": 0.})
    row = probe.sample(0, frame)
    assert row["chain_leaves"] == 3
    assert row["orthogonal_depth_m"] == 21
    frame.t_s = .017
    probe.sample(1, frame)
    frame.t_s = .038
    frame.active_fluid[6*33:] = False
    assert probe.sample(2, frame)["chain_leaves"] == 1
    frame.t_s = .041
    frame.active_fluid[:] = True
    probe.sample(3, frame)
    assert probe.summary["longest_orthogonal_leaf_s"] == .017
    probe.tr.data["body_id"][:] = 0
    assert probe.sample(4, frame)["chain_leaves"] == 0


def test_bell_requires_a_free_filled_core_not_an_axial_outlier_or_inlet():
    points = []
    for i in range(20):
        # Wide annulus, contracting into a hollow jet of radius four.
        r = max(4, 9-i)
        for x in range(-r, r+1):
            for z in range(-r, r+1):
                if r-1 <= np.hypot(x, z) <= r or (i == 0 and np.hypot(x, z) < r):
                    points.append([x, -i-.5, z])
    points.append([0., -9., 0.])
    hole = len(points)
    points.extend([x, -i-.5, z] for i in range(7, 11) for x in range(-3, 4)
                  for z in range(-3, 4) if np.hypot(x, z) < 3)
    probe, frame = synthetic_probe(opposed_bell, points, {"jet_radius_m": 3., "impact_y_m": 0.})
    frame.active_fluid[hole:] = False
    row = probe.sample(0, frame)
    assert row["bell_throat_radius_m"] is not None
    assert not row["bell_axis_filled"]
    frame.t_s = .03
    frame.active_fluid[:] = True
    row = probe.sample(1, frame)
    assert row["bell_axis_fill_y_m"] == -9.
    assert probe.summary["first_bell_axis_fill_s"] == .03
    probe.tr.data["body_id"][:] = 0
    assert not probe.sample(2, frame)["bell_axis_filled"]


def test_external_lifetime_reentry_and_new_birth_are_distinct(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Paths().root/"scripts/jeske23"))
    from measure_extensions import endpoint_ledger

    work = tmp_path/"native_raw"
    (work/"frames").mkdir(parents=True)
    save_json(work/"driver.json", {"length_m": 1.})
    save_json(work/"effective.json", {"particle_mass_kg": .5})
    save_json(work/"native_counts.json", {"observed_births": 2})
    case = dict(emitters=[], outflows=[dict(min=[-1.]*3, max=[1.]*3)])
    frames = []
    for i, (serial, x) in enumerate([(0, 0.), (0, -1.1), (0, -.99), (1, 0.)]):
        np.savez(work/"frames"/f"frame_{i:06d}.npz", serial=[serial], x=[[0., x, 0.]])
        live = np.array([x >= -1.])
        frames.append(Frame(t_s=i*.1, x=None, active_fluid=live, born_fluid=live.copy()))
    tr = SimpleNamespace(nf=1, data={"mass": np.array([.5])}, info={"dx_m": 1.}, outer=range(len(frames)),
                         frame=frames.__getitem__)
    ledger = endpoint_ledger(tmp_path, case, tr)
    assert (ledger["births"], ledger["reentries"], ledger["exited"], ledger["final"]) == (2, 1, 2, 1)
    assert ledger["first_reentry_s"] == .2 and ledger["mass_error_kg"] == 0.
    frames[2].born_fluid[:] = False
    with pytest.raises(ValueError, match="Native lifetimes"):
        endpoint_ledger(tmp_path, case, tr)
