import math
from types import SimpleNamespace

import numpy as np
import pytest

from sphbench.cases import construct, description
from sphbench.io import Paths
from sphbench.ir import stage_steps
from sphbench.probes import Probe
from sphbench.probes_group2 import bell, crown, nozzle_backflow


@pytest.mark.parametrize("level", ["base", "standard", "fine"])
def test_emitter_clocks_and_impact_clearances(level):
    paths = Paths()
    for name in ("g2_stream_over_sphere", "g2_colliding_jets", "g2_water_bell"):
        spec = description(paths, name, level)
        dt = spec["stages"][0]["dt_s"]
        assert stage_steps(spec["stages"][0]) > 0
        dx = spec["resolutions"][level]["diameter"]
        for arm in spec["arms"]:
            case, _ = construct(paths, spec, arm, level)
            for emitter in case["emitters"]:
                assert dt*np.dot(emitter["velocity"], emitter["normal"]) <= dx*(1+1e-12)
        target = spec["solids"][0]
        emitter = spec["emitters"][0]
        if name == "g2_colliding_jets":
            direction = np.array(emitter["normal"])
            np.testing.assert_allclose(emitter["origin"] + .006*direction, 0., atol=1e-15)
            angle = np.degrees(np.arccos(direction @ spec["emitters"][1]["normal"]))
            assert 50 <= angle <= 60 and 2*emitter["p1"]/dx >= 8
        elif name == "g2_stream_over_sphere":
            assert emitter["origin"][1]-target["radius"] >= .0049
            assert target["subdivisions"] >= 3 and emitter["p1"]**2/(2*target["radius"]*dx) > 1.2
        else:
            angle = math.radians(target["cap_angle_deg"])
            assert 2*dt*abs(emitter["velocity"][1]) == pytest.approx(dx)
            assert emitter["origin"][1]-target["radius"]*math.tan(angle) >= .0049
            assert spec["outflows"][0]["max"][1] > max(w["center"][1] for w in spec["solids"])
            # Finite-rim catenary with exit speed equal to inlet speed and tangent ejection.
            speed = abs(emitter["velocity"][1])
            length = spec["physics"]["rho0"]*(emitter["p1"]*speed)**2/(4*.144)
            widest = length - (length-target["radius"])*math.sin(angle)
            assert emitter["p1"]**2/(2*widest*dx) > 1.1


def test_closing_curtain_remains_separate_from_the_inlet_interface(monkeypatch):
    monkeypatch.syspath_prepend(str(Paths().root/"scripts/jeske23"))
    from measure_jeske_alignment import bell_frame

    dx = .0015
    angles = 2*np.pi*(np.arange(96)+.3)/96
    sections = []
    for depth in np.arange(0., .105, dx):
        radius = np.interp(depth, [0., .015, .05, .105], [.012, .012, .003, .003])
        sections.append(np.column_stack((radius*np.cos(angles), np.full(96, -depth), radius*np.sin(angles))))
    bridge = np.zeros((9, 3))
    bridge[:, 0] = np.arange(9)*dx
    points = np.concatenate([bridge, *sections])
    case = dict(probes={"opposed_bell": {"jet_radius_m": .006}},
                emitters=[{"origin": [0., y, 0.]} for y in (-.01, .01)],
                outflows=[{"min": [-.06, -.12, -.06], "max": [.06, .02, .06]}])
    result = bell_frame(points, np.arange(len(points)) % 2, dx, case, {}, nozzle_floor_y=-.014)
    assert result["inlet_core_y_m"] == pytest.approx(0.)
    assert result["impact_core_y_m"] < -.05
    assert result["sheet_depth_p95_m"] > .09 and result["sheet_min_azimuth"] == 1.
    assert result["section90_n"] > 0 and result["section90_axis_n"] == 0
    assert result["section90_radial_median_m"] == pytest.approx(.003)


def test_crown_excludes_impacting_drop_after_components_merge():
    dx = .001
    points = dx*np.array([[2,0,0], [2.5,1,0], [2.7,2.4,0]])
    tr = SimpleNamespace(nf=3, data=dict(mass=np.ones(3), body_id=np.array([0,1,1])))
    probe = Probe(crown, dict(level_y_m=0., drop_radius_m=2*dx, cup_radius_m=10*dx),
                  {"physics": {"diameter": dx}}, tr, None)
    frame = SimpleNamespace(x=points, active_fluid=np.ones(3,bool), v=np.zeros_like(points))
    assert probe.sample(0,frame)["crown_height_m"] == 0.
    points[0,1] = .8*dx
    assert probe.sample(1,frame)["crown_height_m"] == pytest.approx(1.3*dx)


def test_oblique_nozzle_probe_excludes_inactive_and_off_axis_centres():
    paths = Paths()
    spec = description(paths, "g2_colliding_jets")
    case, arrays = construct(paths, spec, "standard_water", "base")
    nf = case["counts"]["liquid_slots"]
    tr = SimpleNamespace(nf=nf, data={**arrays, "tri": arrays["surface"]})
    probe = Probe(nozzle_backflow, case["probes"]["nozzle_backflow"], case, tr, None)
    active = np.zeros(nf,bool)
    active[:2] = True
    frame = SimpleNamespace(x=arrays["x_initial"].copy(), active_fluid=active)
    origin = np.array(case["emitters"][0]["origin"])
    direction = np.array(case["emitters"][0]["normal"])
    frame.x[:3] = origin - .003*direction
    frame.x[1,2] += .005
    assert probe.sample(0,frame)["particles_behind_nozzle_cap"] == 1
    frame.x[0] = origin
    assert probe.sample(1,frame)["particles_behind_nozzle_cap"] == 0
    assert probe.summary["max_particles_behind_nozzle_cap"] == 1


@pytest.mark.parametrize("broken", [False, True])
def test_bell_tracks_a_returning_ring_alongside_the_stem(broken):
    dx = .0003
    radius = .0035
    theta = np.arange(48)*2*np.pi/48
    if broken:
        theta = theta[np.arange(48) % 16 < 13]
    sections = [(radius-.00015,.00024), (radius+.00005,0.)]
    sections += [(radius-i*.00012, -i*dx) for i in range(1,8)]
    x = np.vstack([np.column_stack([r*np.cos(theta), np.full_like(theta,y), r*np.sin(theta)]) for r,y in sections])
    tr = SimpleNamespace(nf=len(x), data={"mass":np.ones(len(x))})
    opt = dict(rim_y_m=0., target_radius_m=radius, cap_angle_deg=58., stem_radius_m=.001,
               post_height_m=.004, rim_thickness_m=.0004)
    probe = Probe(bell, opt, {"physics":{"diameter":dx, "rho0":1000.}}, tr, None)
    row = probe.sample(0,SimpleNamespace(x=x,active_fluid=np.ones(len(x),bool)))
    if broken:
        assert row["lower_ring_y_m"] is None and row["widest_ring_radius_m"] is None
        assert 0 < row["connected_sheet_fraction"] < .5
        return
    assert row["lower_ring_y_m"] == pytest.approx(-7*dx)
    assert row["closure_fraction"] > .2 and row["ring_azimuthal_fraction"] == 1.
    assert row["widest_ring_volume_thickness_m"] > 0 and row["connected_sheet_fraction"] == 1.
