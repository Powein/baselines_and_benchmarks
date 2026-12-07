from types import SimpleNamespace

import numpy as np
import pytest
import trimesh
from scipy.spatial import cKDTree

from sphbench.adapters import adapters
from sphbench.assets import fluid_sampler as fluid
from sphbench.assets.geometry import box_tets, elevate, exterior, quality, sphere_tets, volumes
from sphbench.cases import construct, description, solid_geometry
from sphbench.io import Paths, read_json, save_json
from sphbench.ir import build, load_arrays, stage_steps, validate, verify_controls, write_bundle
from sphbench.probes import Probe, load_probes
from sphbench.probes_group3 import _skin_faces, armadillo_jet, armadillo_lift, ball_collision
from sphbench.trajectory import Frame, write_trajectory
from sphbench.visuals import Panels, _solid_detail, curves


def test_sphere_tets_and_oriented_samples():
    center, radius = np.array([.002, -.001, .004]), .003
    x, t = sphere_tets(center, radius, 4)
    assert (volumes(x,t) > 0).all()
    np.testing.assert_allclose(np.linalg.norm(x[np.unique(exterior(t))]-center, axis=1), radius)
    px, sub, macro = elevate(x, t)
    assert quality(px, sub)["min_mean_ratio"] > .15
    assert len(sub) == 8*len(macro)
    axis = np.array([-.6, -.8, 0.])
    s = fluid.sample_cylinder(center, .0015, .008, .0002, axis)
    axial = (s.x-center) @ axis
    assert np.ptp(axial) == pytest.approx(.008-.0002)
    assert np.linalg.norm(s.x-center-axial[:,None]*axis, axis=1).max() <= .0015
    assert s.volume_m3 == pytest.approx(np.pi*.0015**2*.008)
    shell = fluid.sample_spherical_shell(center, .0031, .00385, .000215)
    r = np.linalg.norm(shell.x-center, axis=1)
    assert r.min() >= .0031 and r.max() <= .00385
    assert shell.volume_m3 == pytest.approx(4*np.pi*(.00385**3-.0031**3)/3)
    with pytest.raises(ValueError, match="radii"):
        fluid.sample_spherical_shell(center, .004, .003, .0002)
    with pytest.raises(ValueError, match="axis"):
        fluid.sample_cylinder(center, .0015, .008, .0002, [0,0,0])


def test_rotation_precedes_translation_for_p2_grip():
    spec = dict(shape="box", lo=[0,0,0], hi=[.001,.002,.003], cells=[1,1,1],
                rotate_xyz_deg=[0,0,180], translate_m=[.01,.02,0])
    x, cells, macro, tri = solid_geometry(spec, "p2p0", None)
    np.testing.assert_allclose(x.min(axis=0), [.009,.018,0], atol=1e-16)
    np.testing.assert_allclose(x.max(axis=0), [.01,.02,.003])
    assert len(cells) == 8*len(macro) and len(tri) and volumes(x,cells).min() > 0


def test_local_grip_selects_only_vertices_inside_the_posed_box():
    paths = Paths()
    s = description(paths, "g3_wet_soft_balls_collision")
    s["solids"][0]["fixed_bounds_m"] = [[-.0075,-.0005,-.0005],[-.006,.0005,.0005]]
    m, a = construct(paths, s, "dry", "base")
    g = m["groups"][0]
    x = a["x_initial"][:g["count"]]
    lo, hi = s["solids"][0]["fixed_bounds_m"]
    expected = ((x >= lo) & (x <= hi)).all(axis=1)
    assert 0 < expected.sum() < len(x)
    np.testing.assert_array_equal(a["fixed"][:len(x)], expected)
    s["solids"][0]["fixed_bounds_m"] = [[0,1,0],[1,1,1]]
    with pytest.raises(ValueError, match="select no nodes"):
        construct(paths, s, "dry", "base")


def test_dip_withdrawal_keeps_the_validated_stroke_at_all_resolutions():
    for level in ("base", "standard", "fine"):
        case = description(Paths(), "g3_armadillo_dip_lift", level)
        stages = case["stages"]
        velocities = [s["prescribed_supports"][0]["velocity"] for s in stages]
        np.testing.assert_allclose(velocities, [[0,0,0],[0,.18,0],[0,0,0]])
        assert velocities[1][1]*stages[1]["duration_s"] == pytest.approx(.0288)
        assert sum(s["duration_s"] for s in stages) == pytest.approx(.2)
        assert case["visualization"]["keyframe_times_s"][-1] == pytest.approx(.2)


def test_ball_linear_and_quadratic_experiments_share_the_actual_collision_mesh():
    paths = Paths()
    spec = description(paths, "g3_wet_soft_balls_collision", "standard")
    linear, a = construct(paths, spec, "thin_liquid", "standard")
    quadratic, b = construct(paths, spec, "p2_thin_liquid", "standard")
    assert linear["counts"]["fem_tetrahedra"] == 8*quadratic["counts"]["fem_tetrahedra"] == 6144
    assert "tet10" not in a and len(b["tet10"]) == 768
    for field in a:
        np.testing.assert_array_equal(a[field], b[field])


def test_detail_uses_shared_real_endpoints_and_solid_bounds(tmp_path):
    paths = Paths()
    panels = []
    for arm, shift in (("thin_liquid",0.), ("dry",.006)):
        run = tmp_path/arm
        case, a = construct(paths, description(paths,"g3_wet_soft_balls_collision"), arm, "base")
        (run/"case_bundle").mkdir(parents=True)
        save_json(run/"case_bundle/case.json", case)
        save_json(run/"run_meta.json", dict(solver="sphipc_cuda"))
        (run/"metrics.csv").write_text("axial_compression,bridge_mass_kg\n0,0\n0,0\n", encoding="ascii")
        x = a["x_initial"].copy()
        x[np.unique(a["tets"]), 0] += shift
        if case["counts"]["liquid_slots"]:
            x[0,0] = 1.
        write_trajectory(run/"standard_trajectory", case, a, 2, [Frame(0.,a["x_initial"]),Frame(.001,x)])
        panels.append(Panels(run, 1.))
    out = tmp_path/"closeup.png"
    details = _solid_detail(panels, ["xy"], .001, out)
    lo, hi = details["bounds_m"]
    assert lo[0] < -.007 and .013 < hi[0] < .025
    assert details["time_s"] == .001 and out.read_bytes().startswith(b"\x89PNG")
    with pytest.raises(ValueError, match="outer frame"):
        _solid_detail(panels, ["xy"], .0005, out)


def test_cached_quadratic_asset_can_use_its_existing_straight_subcells(tmp_path):
    coarse_x, coarse_t = box_tets([0]*3, [.003]*3, [1]*3)
    x, tets, tet10 = elevate(coarse_x, coarse_t)
    np.savez(tmp_path/"mesh.npz", x=x, tets=tets, tet10=tet10)
    registry = SimpleNamespace(prepare=lambda _asset, _variant: tmp_path)
    spec = dict(shape="asset", asset="sample", variant="standard", p1_subcells=True)
    linear_x, linear_t, macro, _ = solid_geometry(spec, "p1", registry)
    np.testing.assert_array_equal(linear_x, x)
    np.testing.assert_array_equal(linear_t, tets)
    assert not len(macro)
    corners, cells, _, _ = solid_geometry({**spec,"p1_subcells": False}, "p1", registry)
    assert len(corners) == len(coarse_x) and len(cells) == len(coarse_t)


def test_native_audit_distinguishes_an_injective_quadratic_shear_from_its_linear_subcells(tmp_path):
    paths = Paths()
    native = adapters(paths)["sphipc_cpu"]
    if not native.exe.is_file():
        pytest.skip("Native geometry replay executable unavailable")
    spec = description(paths, "g3_wet_soft_balls_collision", "base")
    length, dt = .003, .001
    spec["solids"] = [dict(name="test", shape="box", lo=[0,0,0], hi=[length]*3,
                           cells=[1]*3, young_Pa=3200., poisson=.38, density_kg_m3=1050.)]
    spec["stages"] = [dict(name="shear", duration_s=dt, dt_s=dt)]
    spec["probes"] = {}
    m, a = construct(paths, spec, "p2_dry", "base")
    bundle = write_bundle(tmp_path/"bundle", m, a)
    work = tmp_path/"native"
    native.prepare_input(bundle, work)
    job = work/"shear"
    # The exact quadratic map (x+4*(y+z)^2/L, y, z) has unit Jacobian for the entire chord.
    end = a["x_initial"].copy()
    end[:,0] += 4*(end[:,1]+end[:,2])**2/length
    end.astype("<f8").tofile(job/"accepted_x.f64")
    (job/"accepted_trace.csv").write_text("step,time_s,pairs\n1,.001,0\n", encoding="ascii")
    (job/"outer_frames.csv").write_text("frame,time_s,segment,unused\n1,.001,1,0\n", encoding="ascii")
    (job/"steps.csv").write_text("accepted,time_start_s,time_end_s,actual_dt_s\n1,0,.001,.001\n", encoding="ascii")
    report = native.run_audit(bundle, work, tmp_path)
    assert report["tet_inversion_failures"] == 0 and report["min_segment_det_F"] == pytest.approx(1.)
    assert not report["passed"] and report["linear_collision_tet_failures"] == 1
    assert report["min_linear_collision_segment_det_F"] < -1


@pytest.mark.parametrize("name,probe", [
    ("g3_armadillo_water_jet","armadillo_jet"), ("g3_armadillo_dip_lift","armadillo_lift"),
    ("g3_wet_soft_balls_collision","ball_collision")])
def test_three_clocks_and_registered_probe(name, probe):
    paths = Paths()
    suite = read_json(paths.root/"suites"/(name+".json"))
    for level in ("base", "standard", "fine"):
        s = description(paths, name, level)
        arms = set(suite["arms"])
        supplement = "_p1" if name.startswith("g3_armadillo_") else "_p2"
        arms.update(read_json(paths.root/"suites"/(name+supplement+".json"))["arms"])
        assert set(s["arms"]) == arms
        assert all(stage_steps(stage) > 0 for stage in s["stages"])
        linear = level == "base" or name == "g3_wet_soft_balls_collision"
        assert s["physics"]["joint_solid"] == ("p1" if linear else "p2p0")
        s["physics"].update(s["resolutions"][level])
        installed, = load_probes(s, None, None)
        assert installed.fn.__name__ == probe


def test_dry_control_reindexes_but_preserves_both_solids(tmp_path):
    paths = Paths()
    name = "g3_wet_soft_balls_collision"
    suite = read_json(paths.root/"suites"/(name+".json"))
    bundles = [build(paths, name, arm, "standard", tmp_path/arm) for arm in suite["arms"]]
    verify_controls(bundles, "thin_liquid", suite["varied_fields"], suite["expected_invariants"])
    wet, dry = validate(bundles[0]), validate(bundles[2])
    assert 15000 <= wet["counts"]["liquid_slots"] <= 40000
    assert dry["counts"]["liquid_slots"] == 0
    assert wet["hashes"]["solids_sha256"] == dry["hashes"]["solids_sha256"]
    arrays = load_arrays(bundles[2], dry, mmap=False)
    arrays["mass"][-1] *= 2
    altered = write_bundle(tmp_path/"altered", dry, arrays)
    with pytest.raises(ValueError, match="Domain invariant"):
        verify_controls([bundles[0],altered], "thin_liquid", {"dry": suite["varied_fields"]["dry"]},
                        {"dry": ["solids_sha256"]})


def test_small_face_interior_edge_and_out_of_range():
    tri = 1e-5*np.array([[[0,0,0],[3,0,0],[0,3,0]], [[0,0,2],[3,0,2],[0,3,2]]])
    points = 1e-5*np.array([[1,1,.05],[-.03,0,0],[1,1,1.97],[1,1,3]])
    np.testing.assert_array_equal(_skin_faces(points, cKDTree(points), tri, .06e-5), [0,0,1,-1])


def test_signed_clearance_at_a_micrometre_scale_face_interior():
    mesh = trimesh.creation.box(extents=[3e-5]*3)
    points = np.array([[.3e-5,-.4e-5,1.6e-5], [.3e-5,-.4e-5,1.4e-5]])
    np.testing.assert_allclose(fluid.signed_distance(mesh, points, mesh_units=True), [-1e-6,1e-6], atol=1e-15)


def test_jet_impulse_excludes_free_fall_and_deflection_excludes_grip_motion():
    ref = np.array([[0,0,0],[.001,.019,0],[0,.012,0],[0,.019,.001]])
    fluid_x = np.array([[0,.04,0],[0,.05,0]])
    x = np.vstack((fluid_x,ref))
    tr = SimpleNamespace(nf=2, data=dict(x_ref=x.copy(), mass=np.array([1e-5,2e-5,1.,1.,1.,1.]),
                                         fixed=np.array([0,0,1,0,0,0]), body_id=np.array([0,0,1,1,1,1]),
                                         tri=np.array([[3,4,5]])))
    case = dict(physics={"diameter":.0002,"gravity":-9.81}, groups=[dict(name="target",id=1,start=2,count=4)])
    p = Probe(armadillo_jet, dict(body="target",axis=[0,-1,0]),case,tr,None)
    frame = Frame(0.,x,np.zeros_like(x),active_fluid=np.ones(2,bool))
    frame.v[:2,1] = -1.
    assert p.sample(0,frame)["axial_jet_drag_N"] is None
    frame.t_s = .005
    frame.v[:2,1] -= 9.81*frame.t_s
    frame.x[2:,0] += .001
    free = p.sample(1,frame)
    assert free["axial_fluid_impulse_Ns"] == pytest.approx(0., abs=1e-16)
    assert free["ear_deflection_m"] == pytest.approx(0., abs=1e-16)
    frame.t_s = .010
    frame.v[:2,1] = 0.
    frame.x[3,0] += .002
    loaded = p.sample(2,frame)
    assert loaded["axial_fluid_impulse_Ns"] == pytest.approx(3e-5*(1+9.81*.010))
    assert loaded["ear_deflection_m"] == pytest.approx(.002)


def test_free_restitution_needs_opening_gap_and_no_connected_film():
    paths = Paths()
    s = description(paths, "g3_wet_soft_balls_collision")
    case, a = construct(paths, s, "dry", "base")
    tr = SimpleNamespace(nf=0, data={**a, "tri": a["surface"]})
    p = Probe(ball_collision, case["probes"]["ball_collision"], case, tr, None)
    f = Frame(0., a["x_initial"].copy(), a["v_initial"].copy(), active_fluid=np.empty(0,bool))
    assert p.sample(0,f)["free_restitution"] is None
    f.v *= -.4
    f.t_s = .001
    assert p.sample(1,f)["free_restitution"] is None
    f.x[:,0] += np.where(a["body_id"] == 0,.0012,-.0012)
    f.t_s = .002
    assert p.sample(2,f)["free_restitution"] is None
    f.x[:] = a["x_initial"]
    f.t_s = .008
    row = p.sample(3,f)
    assert row["free_restitution"] == pytest.approx(.4) and row["film_bridge"] == 0
    assert row["axial_compression"] == pytest.approx(0.)


def test_wet_connection_survives_outside_mass_cylinder_and_ends_on_a_real_break():
    dx = .0002
    # Two facing corners lie outside the transverse inventory cylinder but share one filament.
    left = np.array([[-.0015,0,0],[-.001,0,0],[-.001,.001,0],[-.001,0,.001]])
    right = left.copy()
    right[:,0] *= -1
    filament = np.column_stack((np.arange(-4,5)*dx, np.full(9,.00085), np.zeros(9)))
    x = np.vstack((filament,left,right))
    case = dict(physics={"diameter":dx}, groups=[dict(name=n,id=i+1,start=9+i*4,count=4)
                                                for i,n in enumerate(("left","right"))])
    tr = SimpleNamespace(nf=9,data=dict(x_ref=x, mass=np.ones(len(x)), body_id=np.repeat([0,1,2],[9,4,4]),
                                        tri=np.array([[10,11,12],[14,15,16]])))
    p = Probe(ball_collision, dict(bodies=["left","right"],impact_speed_m_s=1.), case, tr, None)
    frame = Frame(0.,x,np.zeros_like(x),active_fluid=np.ones(9,bool))
    frame.v[13:,0] = .3
    attached = p.sample(0,frame)
    assert attached["film_bridge"] == 1 and attached["bridge_mass_kg"] == 0.
    assert attached["free_restitution"] is None
    frame.active_fluid[4] = False
    frame.t_s = .001
    separate = p.sample(1,frame)
    assert separate["film_bridge"] == 0 and separate["observed_break_time_s"] == frame.t_s
    assert separate["free_restitution"] == pytest.approx(.3)


def test_lift_inventory_excludes_detached_spray_and_tracks_grip_translation():
    dx = .0002
    ref = np.array([[.007,.003,0], [.008,.003,0], [.007,.004,0], [0,.02,0]])
    shift = np.array([0,.001,0])
    liquid = np.array([[.0071,.00405,.00008], [.0072,.00405,.0002], [-.004,.006,0], [0,-.002,0]])
    points = np.vstack((liquid,ref+shift))
    tr = SimpleNamespace(nf=4, data=dict(x_ref=np.vstack((liquid,ref)), mass=np.ones(8), fixed=np.arange(8)==7,
                                         tri=np.array([[4,5,6]]), body_id=np.array([0]*4+[1]*4)))
    case = dict(physics={"diameter": dx}, groups=[dict(name="target", id=1, start=4, count=4)])
    p = Probe(armadillo_lift, dict(body="target",level_y_m=.003), case, tr, None)
    row = p.sample(0,Frame(0., points, active_fluid=np.ones(4,bool)))
    assert row["entrained_mass_kg"] == row["near_tip_mass_kg"] == 2
    assert row["residual_mass_kg"] == 2 and row["fully_emerged"]
    assert row["isolated_drop_mass_kg"] == row["largest_drop_mass_kg"] == 2 and row["isolated_drop_count"] == 1
    assert row["tip_sag_m"] == pytest.approx(0., abs=1e-16)
    assert row["bath_bridge"] == 0 and row["observed_break_time_s"] is None
    p.options["level_y_m"] = .0037
    points[2:4] = [[.0071,.00380,.00008], [.0071,.00348,.00008]]
    bridged = p.sample(1, Frame(.001,points,active_fluid=np.ones(4,bool)))
    assert bridged["bath_bridge"] and bridged["residual_mass_kg"] is None
    assert bridged["isolated_drop_mass_kg"] == 0
    p.options["level_y_m"] = .00395
    immersed = p.sample(2, Frame(.002,points,active_fluid=np.ones(4,bool)))
    assert not immersed["fully_emerged"]
    assert immersed["bath_bridge"] is None and immersed["observed_break_time_s"] is None
    assert immersed["residual_mass_kg"] is None and immersed["entrained_mass_kg"] is None
    p.options["level_y_m"] = .0037
    assert p.sample(3, Frame(.003,points,active_fluid=np.ones(4,bool)))["bath_bridge"]
    points[3,0] -= .005
    detached = p.sample(4, Frame(.004,points,active_fluid=np.ones(4,bool)))
    assert detached["residual_mass_kg"] == 3 and detached["observed_break_time_s"] == .004
    assert detached["isolated_drop_mass_kg"] == 3
    # Re-immerse just one solid vertex, preserving the drop on the exposed face.
    points[6,1] = .00368
    hanging = p.sample(5, Frame(.005,points,active_fluid=np.ones(4,bool)))
    assert not hanging["fully_emerged"] and hanging["residual_mass_kg"] is None
    assert hanging["isolated_drop_mass_kg"] == 3


def test_lift_curves_preserve_unobserved_intervals_and_physical_units(tmp_path, monkeypatch):
    from matplotlib.figure import Figure
    for name in ("case_bundle", "standard_trajectory"):
        (tmp_path/name).mkdir()
    save_json(tmp_path/"case_bundle/case.json", {"probes": {"armadillo_lift": {}}})
    save_json(tmp_path/"standard_trajectory/index.json", {"frames": 4})
    save_json(tmp_path/"summary.json", {"arm":"sample", "solver":"sphipc_cuda"})
    (tmp_path/"metrics.csv").write_text(
        "t_s,isolated_drop_mass_kg,residual_mass_kg,tip_sag_m,bath_bridge\n"
        "0,0,,0,\n.001,.000002,.000002,.001,0\n.002,0,,.002,\n.003,0,0,.003,0\n",
        encoding="utf-8")
    result = {}
    def capture(fig, *args, **kwargs):
        result["residual"] = fig.axes[1].lines[0].get_ydata()
        result["bridge_style"] = fig.axes[3].lines[0].get_drawstyle()
    monkeypatch.setattr(Figure, "savefig", capture)
    curves([tmp_path], tmp_path/"plot.png")
    np.testing.assert_allclose(result["residual"], [np.nan,2.,np.nan,0.], equal_nan=True)
    assert result["bridge_style"] == "steps-post"
