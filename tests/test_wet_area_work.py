from pathlib import Path

import numpy as np
import pytest

from sphbench.assets.geometry import volumes
from sphbench.io import csv_rows, read_json


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def area(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT/"scripts"/"wet_contact"))
    import area_work
    return area_work


@pytest.mark.parametrize("width", [2, 4])
def test_stationary_samples_and_top_coating(area, width):
    a = area.fixture(width)
    nf = width**2 * 2
    x = a["x_ref"]
    assert x.shape == (nf+8, 3) and a["fixed"].all()
    np.testing.assert_array_equal(a["x_initial"], x)
    assert x[:nf, 1].min() - x[nf:, 1].max() == pytest.approx(.5e-3)
    assert a["mass"][:nf].sum() == pytest.approx(nf*1e-6)
    assert a["mass"][nf:].sum() == pytest.approx(4e-6)
    v = volumes(x, a["tets"])
    assert len(v) == 6 and (v > 0).all()
    stretched = x.copy()
    stretched[nf:, 0] *= 1.5
    np.testing.assert_allclose(volumes(stretched, a["tets"])/v, 1.5)
    coating = a["surface_material"].astype(bool)
    assert coating.sum() == 2
    np.testing.assert_array_equal(coating, (x[a["surface"], 1] == 0).all(axis=1))


def test_signed_work_cancels_background_but_retains_opposing_loads(area):
    q0 = 6e-5
    sides = np.array([-q0, q0])
    neutral = np.arange(area.STEPS*2).reshape(-1, 2)*1e-4
    probes = {i: (-q0*area.L0*area.STRETCH[i], sides) for i in (0, area.STEPS)}
    q, work, _ = area.measure(neutral+sides, neutral, probes)
    np.testing.assert_allclose(q, q0)
    np.testing.assert_allclose(work, q0*area.L0*(area.STRETCH-1))
    with pytest.raises(ValueError, match="wetting gradient"):
        area.measure(neutral-sides, neutral, probes)
    with pytest.raises(ValueError, match="work vs energy"):
        area.measure(neutral+sides, neutral, {**probes, 0: (0., sides)})
    with pytest.raises(ValueError, match="opposing"):
        area.measure(neutral+q0, neutral, probes)


def test_published_curves_match_replay_and_frozen_energy(area):
    report = ROOT/"docs"/"reports"/"baseline_evidence"
    data = read_json(report/"area_work.json")
    rows = list(csv_rows(report/"area_work.csv"))
    assert data["solver"]["backend"] == "cpu"
    assert data["physics"] == area.PHYSICS
    assert len(rows) == 12*(area.STEPS+1)
    assert {case["width_dx"] for case in data["fixtures"]} == {2, 4}
    for case in data["fixtures"]:
        curves = {}
        for arm in case["arms"]:
            audit = arm["audit"]
            assert audit["accepted_segments"] == audit["completed_frames"] == area.STEPS
            assert audit["fluid_solid_hits"] == audit["tet_segment_failures"] == 0
            assert audit["min_segment_det_F"] == pytest.approx(1.)
            assert audit["midpoint_fd_error_N"] < 1e-12
            key = (arm["area"], arm["angle_deg"])
            points = [row for row in rows if int(row["width_dx"]) == case["width_dx"]
                      and (row["area"], int(row["angle_deg"])) == key]
            stretch, q, work = (np.array([float(r[k]) for r in points])
                                for k in ("stretch", "Q_N", "work_J"))
            np.testing.assert_array_equal(stretch, area.STRETCH)
            np.testing.assert_allclose(np.diff(work), area.L0*np.diff(stretch)*(q[1:]+q[:-1])/2, atol=1e-20)
            probes = arm["probes"]
            assert [p["stretch"] for p in probes] == [1., 1.25, 1.5]
            for p in probes:
                i = np.searchsorted(stretch, p["stretch"])
                assert p["Q_N"] == q[i] and p["work_J"] == work[i]
                assert abs(p["frozen_Q_N"] - q[i]) < 1e-14
                if i:
                    assert p["gradient_error_N"] < 1e-14
                assert abs(work[i] - (probes[0]["energy_J"]-p["energy_J"])) < 2e-12
            curves[key] = (q, work, probes)
        area.check_pairs(curves)
        assert curves["current", 60][1][-1] > 0 > curves["reference", 60][1][-1]
