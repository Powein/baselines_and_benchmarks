from types import SimpleNamespace

import numpy as np
import pytest

from sphbench.cases import construct, description
from sphbench.io import Paths, read_json
from sphbench.ir import build, stage_steps, validate, verify_controls
from sphbench.probes import load_probes
from sphbench.probes_soft_cases import _inner_edge_gap
from sphbench.trajectory import Frame


@pytest.mark.parametrize("suite_id", ["g3_elastocapillary_clumping", "g3_dam_baffle",
                                      "g3_dam_baffle_wet", "g3_wet_pickup"])
def test_controls_and_refinement(tmp_path, suite_id):
    paths = Paths()
    spec = read_json(paths.root/"suites"/f"{suite_id}.json")
    name, baseline = spec["case_id"], spec["baseline_arm"]
    runs = [build(paths, name, arm, "base", tmp_path/arm) for arm in spec["arms"]]
    checks = verify_controls(runs, baseline, spec["varied_fields"], spec["expected_invariants"])
    assert all(checks["differences"][a] for a in spec["arms"] if a != baseline)
    if "dry" in spec["arms"]:
        wet, dry = (validate(tmp_path/a) for a in (baseline, "dry"))
        assert dry["counts"]["liquid_slots"] == 0
        assert wet["hashes"]["solids_sha256"] == dry["hashes"]["solids_sha256"]
    previous = None
    for resolution in ("base", "standard", "fine"):
        case, a = construct(paths, description(paths, name, resolution), baseline, resolution)
        nf = case["counts"]["liquid_slots"]
        assert case["physics"]["joint_solid"] == "p1"
        assert all(stage_steps(stage) for stage in case["stages"])
        assert len(case["visualization"]["comparison_views"]) >= 2
        if previous:
            old_case, old_mass = previous
            assert nf > old_case["counts"]["liquid_slots"]
            assert len(a["tets"]) > old_case["counts"]["fem_tetrahedra"]
            np.testing.assert_allclose([a["mass"][:nf].sum(), a["mass"][nf:].sum()], old_mass, rtol=1e-12)
            assert case["visualization"] == old_case["visualization"]
        previous = case, [a["mass"][:nf].sum(), a["mass"][nf:].sum()]


def _example(name, arm, run, count=2):
    paths = Paths()
    case, a = construct(paths, description(paths, name), arm, "base")
    data = dict(a, tri=a["surface"])
    nf = case["counts"]["liquid_slots"]
    tr = SimpleNamespace(data=data, t=np.arange(count)*.001, nf=nf)
    probe, = load_probes(case, tr, run)
    return probe, Frame(0., a["x_initial"].copy(), active_fluid=np.ones(nf, bool))


def test_strip_lattice_and_bridge(tmp_path):
    p, f = _example("g3_elastocapillary_clumping", "hydrophilic", tmp_path)
    row = p.sample(0, f)
    assert row["tip_gap_m"] == pytest.approx(.0024)
    assert row["bridge_mass_kg"] == pytest.approx(1000*np.pi*.0016**2*.0024)
    assert row["ss_active_terms"] is None
    for g in p.case["groups"][1:]:
        ids = p.tr.data["body_id"] == g["id"]
        assert len(np.unique(f.x[ids, 0].round(10))) == 3
        np.testing.assert_array_equal(p.tr.data["fixed"][ids], f.x[ids, 1] == .0064)
    dry, frame = _example("g3_elastocapillary_clumping", "dry", tmp_path)
    assert dry.sample(0, frame)["attached_mass_kg"] == 0


def test_inner_edge_gap_and_native_clock(tmp_path):
    a = np.array([[-1., 0, 0], [1., 0, 0]])
    b = np.array([[0., -1, 1], [0., 1, 1]])
    assert _inner_edge_gap(a, b) == pytest.approx(1.)
    assert _inner_edge_gap(a, a+[0., 2, 0]) == pytest.approx(2.)
    folder = tmp_path/"native_raw"/"advance"
    folder.mkdir(parents=True)
    (folder/"steps.csv").write_text("time_end_s,ss_active_terms\n.001,7\n", encoding="ascii")
    p, f = _example("g3_elastocapillary_clumping", "dry", tmp_path)
    f.t_s = .001
    assert p.sample(1, f)["ss_active_terms"] == 7
    f.t_s = .002
    with pytest.raises(ValueError, match="clock"):
        p.sample(1, f)


def test_macro_and_micro_are_scaled_without_changing_initial_particle_count(tmp_path):
    macro, a = _example("g3_dam_baffle", "soft", tmp_path)
    micro, b = _example("g3_dam_baffle", "hydrophilic", tmp_path)
    assert macro.tr.nf == micro.tr.nf == 1280
    np.testing.assert_allclose(a.x, b.x*8, atol=1e-15)
    assert macro.case["physics"]["surface_tension"] == 0
    assert micro.case["physics"]["surface_tension"] == pytest.approx(.072)
    assert macro.sample(0, a)["near_baffle_mass_kg"] == micro.sample(0, b)["near_baffle_mass_kg"] == 0
    # Of two downstream chords only the first crosses directly under the fixed foot.
    p, f = _example("g3_dam_baffle", "soft", tmp_path)
    f.x[:2] = [[-.005, .001, 0.], [-.005, .001, .015]]
    p.sample(0, f)
    f.x[:2, 0] = .005
    f.t_s = .001
    assert p.sample(1, f)["slit_crossings"] == 1


def test_baffle_requires_two_resolved_peaks_for_period(tmp_path):
    history = [0., .002, .001, -.001, .001, 0.]
    p, f = _example("g3_dam_baffle", "soft", tmp_path, count=len(history))
    tip = (p.tr.data["body_id"] == 1) & (f.x[:, 1] == .0468)
    for i, shift in enumerate(history):
        f.t_s = i*.001
        f.x[tip, 0] = p.tr.data["x_ref"][tip, 0]+shift
        p.sample(i, f)
    assert p.summary["first_rebound_s"] == pytest.approx(.003)
    assert p.summary["peak_to_peak_period_s"] == pytest.approx(.003)


def test_pickup_release_force_and_exclusive_mass(tmp_path):
    p, f = _example("g3_wet_pickup", "hydrophilic", tmp_path)
    block = p.tr.data["body_id"] == 1
    plate = p.tr.data["body_id"] == 2
    assert not p.tr.data["fixed"][block].any()
    assert np.all(p.tr.data["fixed"][plate])
    mass = p.tr.data["mass"][:p.tr.nf].sum()
    row = p.sample(0, f)
    assert row["block_kg"] == pytest.approx(mass)
    assert row["bridge_connected"] == 0 and row["pull_off_force_N"] is None
    f.t_s = .001
    f.x[plate, 1] -= .0004
    f.wall_force_N = np.zeros((4, 3))
    f.wall_force_N[2, 1] = -.001
    row = p.sample(1, f)
    assert row["bridge_kg"] == pytest.approx(mass)
    assert row["bridge_neck_radius_m"] > 0 and row["pull_off_force_N"] == .001
    f.t_s = .002
    f.x[plate, 1] += .002
    f.x[:p.tr.nf, 1] += .002
    row = p.sample(2, f)
    assert row["plate_kg"] == pytest.approx(mass)
    assert row["bridge_kg"] == row["block_kg"] == 0.
    assert p.summary["break_last_connected_s"] == .001
    assert p.summary["break_first_separated_s"] == .002
    assert p.summary["max_partition_error_kg"] < 1e-18
    # Recontact cancels a premature final-break bracket.
    f.t_s = .003
    f.x[block, 1] += .002
    row = p.sample(3, f)
    assert row["block_lift_m"] == pytest.approx(.002)
    assert p.summary["break_first_separated_s"] is None
