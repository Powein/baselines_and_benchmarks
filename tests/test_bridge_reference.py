from math import acosh, asin, cos, pi, radians, sin, sqrt
import os
from pathlib import Path

import numpy as np
import pytest

from sphbench.io import Paths
from sphbench.ir import load_arrays, validate


@pytest.fixture
def models(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]/"scripts"/"bridge_reference"))
    import bridge_models
    return bridge_models


def test_literature_units_and_half_gap(models):
    # R=1, gamma=1/(2*pi), D=2*sqrt(V/R) gives S+=1 in Willett Eq. 8.
    w, _ = models.fitted_forces(.01, 0., .2)
    assert w == pytest.approx(1/13.1)
    assert models.rupture(.001, 0.) == pytest.approx(.101)
    w, b = models.fitted_forces(.05, radians(30), 0.)
    assert w == pytest.approx(cos(pi/6))
    assert b == pytest.approx(.6600726426851422)
    # SI regression for a full millimetre-scale bridge.
    w, b = models.fitted_forces(.05, radians(30), .7164449919987855/3)
    assert 2*pi*3*.072*w == pytest.approx(.2363425704817786)
    assert 2*pi*3*.072*b == pytest.approx(.3065702313260249)


def test_catenoid_exact_solution(models):
    # Zero pressure gives r(z) = n*cosh(z/n), independent of the quadrature.
    theta, b = radians(30), .25
    n = b*sin(theta+asin(b))
    h = 1-sqrt(1-b*b)
    z = n*acosh(b/n)
    v = pi*(n*n*z + n*b*sqrt(b*b-n*n) - 2*h*h*(1-h/3))
    point = models.YoungLaplace(v, theta).at_neck(n)
    assert point.contact == pytest.approx(b, abs=1e-12)
    assert point.gap == pytest.approx(2*(z-h), abs=1e-12)
    assert point.pressure == pytest.approx(0., abs=1e-11)
    assert point.force == pytest.approx(n, abs=1e-12)


@pytest.mark.parametrize("volume, angle", [(1e-6, 0.), (.001, 30.), (.05, 30.), (.09999, 40.)])
def test_fixed_volume_branch_and_energy(models, volume, angle):
    bridge = models.YoungLaplace(volume, radians(angle))
    assert bridge.touch.gap == pytest.approx(0., abs=1e-12)
    assert bridge.fold.neck < bridge.touch.neck
    for scale in (.99, 1.01):
        assert bridge.at_neck(bridge.fold.neck*scale).gap < bridge.fold.gap
    d, h = .6*bridge.fold.gap, 1e-5*bridge.fold.gap
    p = bridge.at_gap(d)
    assert bridge.fold.neck < p.neck < bridge.touch.neck
    assert p.gap == pytest.approx(d, rel=1e-8)
    assert p.volume == pytest.approx(volume, rel=1e-8, abs=0.)
    derivative = (bridge.at_gap(d+h).energy-bridge.at_gap(d-h).energy)/(2*h)
    assert derivative == pytest.approx(2*pi*p.force, rel=1e-7)
    with pytest.raises(ValueError):
        bridge.at_gap(1.001*bridge.fold.gap)
    with pytest.raises(ValueError):
        models.fitted_forces(volume, radians(angle), 1.001*models.rupture(volume, radians(angle)))


@pytest.mark.parametrize("volume, angle", [(0., 0.), (.1, 30.), (8.55, 30.), (.05, 90.), (np.nan, 10.)])
def test_no_coating_or_angle_extrapolation(models, volume, angle):
    with pytest.raises(ValueError):
        models.YoungLaplace(volume, radians(angle))
    with pytest.raises(ValueError):
        models.fitted_forces(volume, radians(angle), 0.)


def test_g3_bridge_inventory_and_fixed_hold(models, tmp_path):
    import g3_inventory
    import hold
    reference = g3_inventory.inventory("thin_liquid", "standard")
    assert reference["We_R"] == pytest.approx(93.75)
    assert reference["volume_over_R3"] > 8
    assert not reference["eligible_static_bridge"]
    folder = hold.prepare(Paths(), tmp_path/"hold", 4)
    case = validate(folder)
    a = load_arrays(folder, case, mmap=False)
    nf = case["counts"]["liquid_slots"]
    assert (a["fixed"][nf:] == 1).all() and not a["fixed"][:nf].any()
    assert not a["v_initial"].any()
    assert a["mass"][:nf].sum()/case["physics"]["rho0"] == pytest.approx(.05*reference["radius_m"]**3)
    assert case["hashes"]["initial_liquid_sha256"] != reference["hashes"]["initial_liquid_sha256"]
    left, right = [a["x_initial"][a["body_id"] == index, 0] for index in (1, 2)]
    assert np.ptp(left) == pytest.approx(2*reference["radius_m"])
    assert right.min()-left.max() == pytest.approx(4*reference["dx_m"])
    refined = validate(hold.prepare(Paths(), tmp_path/"half_dt", 4, half_dt=True))
    assert refined["hashes"] == case["hashes"]
    assert refined["stages"][0]["dt_s"] == case["stages"][0]["dt_s"]/2
    assert refined["physics"] == case["physics"]


@pytest.mark.skipif(not os.getenv("SPHBENCH_W11_SOURCE"), reason="optional arXiv:1403.7926v2 source")
def test_w11_experiment_if_available(models):
    # The external manuscript is optional. Tests never retrieve sources online.
    import compare
    source = Path(os.environ["SPHBENCH_W11_SOURCE"])
    report, (gaps, measured, keep, _) = compare.w11(source)
    assert len(gaps) == 47 and keep.sum() == 39
    assert gaps[0] == pytest.approx(.3564299971e-6)
    assert measured[0]*1e6 == pytest.approx(277.932, abs=.01)
    assert report["errors"]["young_laplace"]["mae_N"]*1e6 == pytest.approx(3.03619, abs=1e-4)


def test_pull_preserves_the_metered_bridge_and_stroke(models, tmp_path):
    import pull
    bundles = pull.prepare(Paths(), tmp_path)
    hold = validate(tmp_path/"hold")
    for arm, path in bundles.items():
        case = validate(path)
        assert case["hashes"] == hold["hashes"]
        rest, stroke = case["stages"]
        assert rest["duration_s"] == .024
        assert rest["dt_s"] == stroke["dt_s"] == (.0001 if arm == "half_dt" else .0002)
        left, right = stroke["prescribed_supports"]
        assert left["velocity"][0] == -right["velocity"][0]
        assert stroke["duration_s"]*right["velocity"][0] == pytest.approx(.0012)


def test_pull_break_interval_allows_reconnection_and_censoring(models):
    import pull
    gaps = [1., 2., 3., 4.]
    assert pull.break_interval([1, 0, 1, 0], gaps) == ("lost", [3., 4.])
    assert pull.break_interval([1, 0, 1, 1], gaps) == ("spanning", None)
    assert pull.break_interval([0, 0, 0, 0], gaps) == ("absent", None)


def test_cycle_returns_to_initial_pose_and_retains_rupture_history(models, tmp_path):
    import cycle
    bundles = cycle.prepare(Paths(), tmp_path)
    assert set(bundles) == set(cycle.ARMS)
    hold = validate(tmp_path/"hold")
    for arm, path in bundles.items():
        case = validate(path)
        assert case["hashes"] == hold["hashes"]
        rest, opening, closing, settle = case["stages"]
        assert rest["duration_s"] == .024 and settle["duration_s"] >= .020
        for a, b in zip(opening["prescribed_supports"], closing["prescribed_supports"]):
            assert a["body"] == b["body"]
            assert a["velocity"][0]*opening["duration_s"] == -b["velocity"][0]*closing["duration_s"]
        span = opening["prescribed_supports"][1]["velocity"][0]*.048*2e3
        assert span == pytest.approx({"short": .4, "stationary": 0.}.get(arm, 2.4))
    assert cycle.rupture_latch([.86, 1.26, .86], 1.45).all()
    assert cycle.rupture_latch([.86, 3.26, .86], 1.45).tolist() == [True, False, False]
    with pytest.raises(ValueError, match="Recontact"):
        cycle.rupture_latch([.86, 3.26, 0.], 1.45)


@pytest.mark.parametrize("half_dt", [False, True])
def test_dwell_only_redistributes_rest_time(models, tmp_path, half_dt):
    import dwell
    from sphbench.ir import stage_steps
    runs = dwell.prepare(Paths(), tmp_path, 1700, half_dt)
    brief, held = (validate(runs[k]) for k in ("brief", "held"))
    assert brief["hashes"] == held["hashes"]
    a, b = brief["stages"], held["stages"]
    assert a[0:2] == b[0:2] and a[3] == b[3]
    assert b[2]["duration_s"]-a[2]["duration_s"] == pytest.approx(.024)
    assert a[4]["duration_s"]-b[4]["duration_s"] == pytest.approx(.024)
    for stages in (a, b):
        assert sum(stage_steps(s) for s in stages) == (1080 if half_dt else 540)
        assert stages[4]["duration_s"] >= .020
        for index, sign in ((1, 1), (3, -1)):
            stage = stages[index]
            left, right = stage["prescribed_supports"]
            speed = right["velocity"][0]-left["velocity"][0]
            assert speed == pytest.approx(sign*.05)
            assert speed*stage["duration_s"] == pytest.approx(sign*.00084)
    with pytest.raises(ValueError, match="resolvable"):
        dwell.prepare(Paths(), tmp_path, 1701)
