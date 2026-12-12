from types import SimpleNamespace

import numpy as np
import pytest

from sphbench.cases import description
from sphbench.io import Paths, save_json
from sphbench.ir import stage_steps
from sphbench.probes import Probe, comparison_columns
from sphbench.probes_group1 import _column_turn
from sphbench.probes_group2 import bell, crown
from sphbench.probes_group3 import _ball_release
from sphbench.trajectory import Frame


@pytest.mark.parametrize("level", ["base", "standard", "fine"])
def test_long_windows_keep_shared_clocks_and_allow_the_original_prefix(level):
    paths = Paths()
    for name, prefix, duration in (
        ("g1_capillary_tube", .06, .32),
        ("g2_droplet_crown_splash", .0105, .084),
        ("g2_water_bell", .02688, .0672),
        ("g3_wet_soft_balls_collision", .018, .150),
    ):
        s = description(paths, name, level)
        stage, = s["stages"]
        assert stage_steps(stage)*stage["dt_s"] == pytest.approx(duration)
        assert stage_steps(dict(stage, duration_s=prefix)) > 0
        view = s["visualization"]
        assert prefix in view["keyframe_times_s"] and view["keyframe_times_s"][-1] == duration
        assert len(view["comparison_views"]) >= 2
        if name == "g2_droplet_crown_splash":
            times = view["keyframe_times_s"]
            assert .042 in times and any(.042 < t < duration for t in times)
            assert all(stage_steps(dict(stage, duration_s=t)) > 0 for t in times[1:])
            assert view["bounds_m"][1][0] >= .028  # 42 ms pilot reached 27.64 mm
        if name == "g3_wet_soft_balls_collision":
            times = view["keyframe_times_s"]
            assert .006 in times and .060 in times and any(.060 < t < duration for t in times)
            assert all(stage_steps(dict(stage, duration_s=t)) > 0 for t in times[1:])
            assert stage_steps(stage) == {"base": 600, "standard": 750, "fine": 1000}[level]
            lo, hi = view["bounds_m"]
            assert lo[0] <= -.081 and hi[0] >= .081  # dry spheres move furthest
    bell_case = description(paths, "g2_water_bell", level)
    inlet, = bell_case["emitters"]
    drain, = bell_case["outflows"]
    assert inlet["t_end"] == drain["t_end"] == .0672
    assert drain["min"][1] <= -.075 and drain["min"] == bell_case["visualization"]["bounds_m"][0]
    coating = description(paths, "g1_coating_swap", level)
    assert coating["physics"]["gravity"] == 0.
    assert [s["duration_s"] for s in coating["stages"]] == [.025, .070, .035]
    assert [s["prescribed_supports"][0]["velocity"][1] for s in coating["stages"]] == [-.04, .1, 0.]


@pytest.mark.parametrize("direction", [1, -1])
def test_capillary_turn_ignores_subgrid_noise(direction):
    p = Probe(None, {}, {"physics": {"diameter": .0004}}, None, None)
    for i, height in enumerate([0., .001, .00095, .002, .00185]):
        _column_turn(p, .01*i, direction*height, direction*.0018)
        assert p.summary["column_turn_s"] is None
    _column_turn(p, .05, direction*.0017, direction*.0018)
    assert p.summary["column_turn_s"] == .03
    assert p.summary["column_retreat_m"] == pytest.approx(.0003)
    _column_turn(p, .06, direction*.0019, direction*.0018)
    assert p.summary["column_turn_rise_m"] == direction*.002


def test_dominance_is_insufficient_for_majority_with_free_drops():
    common = dict(solver="cuda", resolution="base", final_time_s=.13, break_first_separated_s=.04)
    lower = dict(common, arm="soft_wettable_lower", final_upper_transfer_fraction=.1, final_upper_minus_lower_fraction=-.3)
    upper = dict(common, arm="soft_wettable_upper", final_upper_transfer_fraction=.6, final_upper_minus_lower_fraction=.5)
    case = {"probes": {"coating_swap": {}}}
    comparison_columns(case, [lower, upper])
    assert lower["swap_dominant_side_reversed"] and not lower["swap_majority_reversed"]
    lower["final_upper_minus_lower_fraction"] = -.5
    comparison_columns(case, [lower, upper])
    assert upper["swap_majority_reversed"]
    upper["break_first_separated_s"] = None
    comparison_columns(case, [lower, upper])
    assert upper["swap_majority_reversed"] is None


def test_coating_recount_rejects_an_owner_swap_with_unchanged_total_mass(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Paths().root/"scripts/common"))
    from verify_coating_inventory import recount

    tr = tmp_path/"standard_trajectory"
    tr.mkdir()
    np.save(tr/"t_s.npy", [0.])
    np.save(tr/"mass.npy", [.001, .001])
    (tmp_path/"case_bundle").mkdir()
    save_json(tmp_path/"case_bundle/case.json", {"counts": {"liquid_slots": 2}})
    save_json(tmp_path/"summary.json", dict(arm="test", break_last_connected_s=None, break_first_separated_s=None))
    (tmp_path/"metrics.csv").write_text(
        "frame,t_s,active_liquid,free_kg,lower_kg,upper_kg,bridge_kg,rim_kg,lower_rim_kg,upper_rim_kg,bridge_rim_kg\n"
        "0,0,2,0,.001,.001,0,0,0,0,0\n", encoding="ascii")
    (tmp_path/"coating_inventory.csv").write_text("slot,owner,mass_kg\n0,lower,.001\n1,upper,.001\n", encoding="ascii")
    np.save(tmp_path/"coating_owner.npy", np.array([[1,2]], dtype=np.uint8))
    assert recount(tmp_path)["max_label_mass_error_kg"] == 0
    np.save(tmp_path/"coating_owner.npy", np.array([[2,1]], dtype=np.uint8))
    with pytest.raises(ValueError, match="Final assignment"):
        recount(tmp_path)


def test_crown_retraction_excludes_ballistic_singletons_and_reports_clumps():
    x = .001*np.array([[3., y, 0.] for y in range(4)] + [[6.,7.,0.], [6.,8.,0.], [12.,17.,0.]])
    tr = SimpleNamespace(nf=len(x), data=dict(body_id=np.zeros(len(x), int), mass=np.ones(len(x))))
    p = Probe(crown, dict(level_y_m=0., drop_radius_m=.002, cup_radius_m=.01),
              {"physics": {"diameter": .001}}, tr, None)
    f = Frame(.011, x, active_fluid=np.ones(len(x), bool))
    high = p.sample(0, f)
    assert high["crown_height_m"] == pytest.approx(.0035)
    assert high["detached_pool_splash_components"] == 2 and high["detached_pool_groups"] == 1
    f.t_s = .019
    x[3,1] = .0018
    low = p.sample(1, f)
    assert low["crown_fall_from_peak_m"] == pytest.approx(.001)
    assert p.summary["peak_crown_height_s"] == .011


def test_bell_axis_uses_only_connected_liquid_below_the_stem():
    dx = .0003
    # One filament turning inward below the stem plus an isolated droplet.
    x = dx*np.vstack(([[12., -i, 0.] for i in range(19)], [[12-i, -18., 0.] for i in range(1,13)],
                      [[0., -30., 0.]]))
    tr = SimpleNamespace(nf=len(x), data={"mass": np.ones(len(x))})
    opt = dict(rim_y_m=0., target_radius_m=12.1*dx, post_height_m=14*dx, stem_radius_m=3*dx,
               rim_thickness_m=dx)
    p = Probe(bell, opt, dict(physics={"diameter": dx}, outflows=[{"min": [-.02, -.015, -.02]}]), tr, None)
    f = Frame(.04, x, active_fluid=np.ones(len(x), bool))
    row = p.sample(0, f)
    assert row["sheet_axis_y_m"] == pytest.approx(-18*dx) and row["closure_fraction"] is None
    assert row["sheet_floor_clearance_m"] == pytest.approx(.015-18*dx)
    f.active_fluid[-3:-1] = False
    assert p.sample(1, f)["sheet_axis_y_m"] is None


def test_ball_release_revokes_a_transient_break_after_reconnection():
    p = Probe(None, {}, {"physics": {"diameter": .0003}}, SimpleNamespace(nf=10), None)
    _ball_release(p, .018, True, .004, .5, 1.5)
    assert _ball_release(p, .020, False, .005, .45, 1.5)["free_restitution"] == pytest.approx(.3)
    assert _ball_release(p, .021, True, .005, .4, 1.5)["free_restitution"] is None
    assert p.summary["break_first_separated_s"] is None
    _ball_release(p, .022, False, .005, .3, 1.5)
    last = _ball_release(p, .03, False, .008, .35, 1.5)
    assert p.summary["break_last_connected_s"] == .021 and p.summary["break_first_separated_s"] == .022
    assert last["free_restitution"] == pytest.approx(.2)
    assert last["free_duration_s"] == pytest.approx(.008)
