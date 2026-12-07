from types import SimpleNamespace

import numpy as np
import pytest
import trimesh
from scipy.spatial.distance import pdist

from sphbench.assets.geometry import exterior
from sphbench.cases import construct, description, fluid_geometry
from sphbench.io import Paths, read_json
from sphbench.ir import build, stage_steps, verify_controls
from sphbench.probes import Probe
from sphbench.probes_group4 import duck_motion, outer_sample_ids, sponge_squeeze
from sphbench.trajectory import Frame


def test_sponge_suite_and_rain_inventory(tmp_path):
    paths = Paths()
    suite = read_json(paths.root / "suites/g4_sponge_squeeze.json")
    bundles = [build(paths, suite["case_id"], arm, "standard", tmp_path / arm) for arm in suite["arms"]]
    check = verify_controls(bundles, suite["baseline_arm"], suite["varied_fields"], suite["expected_invariants"])
    assert check["differences"]["no_surface_tension"] == ["physics.surface_tension"]
    spec = description(paths, suite["case_id"], "standard")
    m, a = construct(paths, spec, suite["baseline_arm"], "standard")
    groups = {g["name"]: g for g in m["groups"]}
    nf = m["counts"]["liquid_slots"]
    drops, = spec["fluid"]
    assert pdist(drops["centers"]).min() > 2*drops["radius"]
    assert 8000 <= nf <= 25000
    fine = description(paths, suite["case_id"], "fine")
    fine_meta, fine_arrays = construct(paths, fine, suite["baseline_arm"], "fine")
    fine_nf = fine_meta["counts"]["liquid_slots"]
    assert 8000 <= fine_nf <= 25000
    assert fine_arrays["mass"][:fine_nf].sum() == pytest.approx(a["mass"][:nf].sum())
    assert a["mass"][:nf].sum() == pytest.approx(1000*len(drops["centers"])*4*np.pi*drops["radius"]**3/3)
    assert m["counts"]["collision_tetrahedra"] == m["counts"]["fem_tetrahedra"]
    for name in ("sponge", "duck"):
        group = groups[name]
        nodes = a["body_id"] == group["id"]
        assert not a["fixed"][nodes].any()
        t = a["tets"][a["body_id"][a["tets"][:, 0]] == group["id"]] - group["start"]
        mesh = trimesh.Trimesh(a["x_ref"][nodes], exterior(t))
        assert mesh.is_volume and mesh.body_count == 1
        if name == "sponge":
            assert mesh.euler_number <= -2  # multiple through-pores
        else:
            assert a["mass"][nodes].sum()/mesh.volume == pytest.approx(390.)
            assert np.ptp(a["x_ref"][nodes, 2]) > .0048  # Wide free-floating waterplane.
            finishes = np.unique(a["surface_material"][a["body_id"][a["surface"][:, 0]] == group["id"]])
            assert set(finishes) == {2, 3, 4}
            assert {m["physics"]["equilibrium_angles"][i] for i in finishes} == {100.}
    assert all(stage_steps(st) > 0 and [law["body"] for law in st["prescribed_supports"]] == ["platen"]
               and not st.get("applied_loads") for st in m["stages"])
    assert sum(stage["duration_s"] for stage in m["stages"]) == pytest.approx(.216)
    assert [stage["dt_s"] for stage in m["stages"][3:6]] == [.0000625]*3
    assert np.cumsum([stage["duration_s"] for stage in m["stages"]])[2:5] == pytest.approx([.092,.0925,.1])
    travel = [stage["duration_s"] * stage["prescribed_supports"][0]["velocity"][1] for stage in m["stages"]]
    assert np.cumsum(travel).min() == pytest.approx(-.0175)
    assert travel[-2:] == pytest.approx([.0085, 0.])


def test_pore_inventory_uses_moving_envelope_and_only_live_ids():
    foam = trimesh.creation.box(extents=[.010]*3).vertices + [0, .020, 0]
    drops = np.array([[0,.020,0], [0,.0248,0], [0,.001,0], [.012,.001,0], [0,.020,0]])
    ref = np.vstack([drops, foam])
    tr = SimpleNamespace(data=dict(x_ref=ref, mass=np.r_[1.,2.,3.,4.,9.,np.ones(len(foam))]))
    case = dict(groups=[dict(name="sponge", start=5, count=len(foam))], physics={"diameter": .001})
    opt = dict(sponge="sponge", rack_top_y_m=.014, rack_bottom_y_m=.012,
               well_lip_y_m=.003, well_half_xz_m=[.005, .004])
    probe = Probe(sponge_squeeze, opt, case, tr, None)
    active = np.array([1,1,1,1,0], dtype=bool)
    start = probe.sample(0, Frame(0, ref, active_fluid=active))
    assert (start["pore_water_kg"], start["well_water_kg"], start["below_rack_water_kg"]) == (1., 3., 7.)
    elevated = Probe(sponge_squeeze, dict(opt, well_floor_y_m=.0015), case, tr, None)
    assert elevated.sample(0, Frame(0, ref, active_fluid=active))["well_water_kg"] == 0.
    moved = ref.copy()
    moved[5:, 1] = .011 + .4*(foam[:, 1]-.020)
    end = probe.sample(1, Frame(.01, moved, active_fluid=active))
    assert end["sponge_compression"] == pytest.approx(.6)
    assert end["pore_water_kg"] == 0.


def test_droplet_group_rejects_double_counted_volume():
    with pytest.raises(ValueError, match="disjoint"):
        fluid_geometry(dict(shape="spheres", radius=.002, centers=[[0, 0, 0], [.003, 0, 0]]), .0005, {})


def test_physical_sampling_uses_existing_outer_states_across_a_clock_change():
    times = np.asarray([0., .001, .002, .00225, .0025, .003, .0035, .004, .0045])
    tr = SimpleNamespace(t=times, outer=np.array([0,1,2,4,5,6,7,8]))
    assert outer_sample_ids(tr, 4, .002) == [0,2,6,7]
    with pytest.raises(ValueError, match="missing"):
        outer_sample_ids(tr, 4, .00125)


def test_rain_end_pore_water_uses_particle_identity_across_drain_and_return():
    foam = trimesh.creation.box(extents=[.010]*3).vertices + [0, .020, 0]
    ref = np.vstack(([[0.,.020,0.], [0.,.030,0.], [0.,.020,0.]], foam))
    mass = np.r_[2., 5., 10., np.ones(len(foam))]
    tr = SimpleNamespace(data=dict(x_ref=ref, mass=mass))
    case = dict(groups=[dict(name="sponge",start=3,count=len(foam))], physics=dict(diameter=.001),
                stages=[dict(name="rain",duration_s=.01)])
    opt = dict(sponge="sponge", rack_top_y_m=.014, rack_bottom_y_m=.012, well_lip_y_m=.003,
               well_half_xz_m=[.005,.004])
    p = Probe(sponge_squeeze, opt, case, tr, None)
    active = np.array([True,True,False])
    assert p.sample(0, Frame(0.,ref,active_fluid=active))["rain_pore_drained_kg"] is None
    assert p.sample(1, Frame(.01,ref,active_fluid=active))["rain_pore_drained_kg"] == 0.
    drained = ref.copy()
    drained[:3,1] = .001
    active[:] = True
    post = p.sample(2, Frame(.02,drained,active_fluid=active))
    assert (post["well_water_kg"], post["rain_pore_drained_kg"], post["rain_pore_in_well_kg"]) == (17.,2.,2.)
    returned = p.sample(3, Frame(.03,ref,active_fluid=active))
    assert (returned["rain_pore_drained_kg"], returned["rain_pore_in_well_kg"]) == (2.,0.)
    assert p.sample(4, Frame(.04,drained,active_fluid=active))["rain_pore_drained_kg"] == 2.


def test_float_separates_mass_weighted_lift_floor_gap_and_rotation():
    ref = np.array([[0.,0.,0.], [1.,0.,0.], [0.,2.,0.], [0.,0.,1.]])
    m = np.array([1., 2., 4., 1.])
    tr = SimpleNamespace(data=dict(x_ref=ref, mass=m, body_id=np.zeros(4, dtype=int)))
    case = dict(groups=[dict(name="duck", start=0, count=4)], physics={"diameter": .1})
    probe = Probe(duck_motion, dict(duck="duck", floor_y_m=0.), case, tr, None)
    rotated = ref[:, [1, 0, 2]].copy()
    rotated[:, 0] *= -1
    x = rotated + [0., 3., 0.]
    reading = probe.sample(1, Frame(.01, x, np.zeros_like(x), wall_force_N=np.array([[0., 5., 0.]])))
    assert reading["duck_com_lift_m"] == pytest.approx(np.average(x[:,1]-ref[:,1], weights=m))
    assert reading["duck_bottom_gap_m"] == 3.
    assert reading["duck_tilt_deg"] == pytest.approx(90.)
    assert reading["duck_fluid_force_y_N"] == 5.
