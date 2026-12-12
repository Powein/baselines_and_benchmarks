from pathlib import Path

import pytest

from sphbench.io import Paths, read_json


@pytest.fixture
def strips(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"/"wet_contact"))
    import strip_report
    import strip_sweep
    return strip_sweep, strip_report


def test_crossed_controls(strips, tmp_path):
    sweep, _ = strips
    bundles = sweep.design(Paths(), tmp_path, "base", [10000, 20000], [30, 90], [30, 90], [1, 2], .0004)
    diff = read_json(tmp_path/"controls.json")["differences"]
    assert len(bundles) == 16
    assert diff["e10000_a30_current"] == []
    assert diff["e10000_a30_reference_half"] == ["physics.wetting_reference_area", "stages.0.dt_s"]
    assert diff["e20000_a90_current"] == ["input.tet_young.sha256", "physics.equilibrium_angles.0"]


def test_contact_requires_both_observables_and_break_is_censored(strips):
    _, report = strips
    samples = [dict(t_s=i, tip_gap_m=gap, ss_active_terms=ss, bridge_mass_kg=mass, attached_mass_kg=1.)
               for i, (gap, ss, mass) in enumerate([(2., "", 1.), (1., 4, 0.), (.5, 0, 1.), (.5, 4, 1.)])]
    row = report.events(samples, 1.)
    assert (row["ss_endpoints"], row["tip_endpoints"], row["first_tip_s"]) == (2, 1, 3.)
    assert row["bridge_losses"] == 1 and row["separated_s"] is None
    samples.append(dict(samples[-1], t_s=4, tip_gap_m=2., ss_active_terms=0, bridge_mass_kg=0.))
    row = report.events(samples, 1.)
    assert row["bridge_losses"] == 2 and (row["last_bridge_s"], row["separated_s"]) == (3., 4.)
    assert not row["final_tip_active"]
    with pytest.raises(ValueError, match="clock"):
        report.events(samples + samples[-1:], 1.)


def test_partial_batch_not_a_negative_result(strips, tmp_path):
    _, report = strips
    (tmp_path/"batch.json").write_text('{"runs": {}, "errors": {}}')
    (tmp_path/"controls.json").write_text('{"varied_fields": {"missing": []}}')
    with pytest.raises(ValueError, match="Incomplete"):
        report.collect(tmp_path)
