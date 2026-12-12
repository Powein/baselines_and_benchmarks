from types import SimpleNamespace
import shutil

import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection, LineCollection, PolyCollection
import numpy as np
import pytest

from sphbench.assets.walls import wall_mesh
from sphbench.catalog_defaults import nozzle
from sphbench.cases import construct, description
from sphbench.drop_physics import central_stress, sessile_equilibrium
from sphbench.io import Paths, fingerprint, read_json, save_json
from sphbench.ir import build
from sphbench.probes import Probe
from sphbench.probes_group1 import capillary
from sphbench.trajectory import Frame, write_trajectory
from sphbench.visuals import Panels, _playback_times, _section_segments, compare


@pytest.mark.parametrize("shape", ["tank", "rim", "cup"])
def test_container_faces_point_into_open_vessel(shape):
    mesh = wall_mesh(dict(shape=shape, lo=[-1,-1,-1], hi=[1,1,1], radius=1., height=2., center=[0,0,0]))
    assert np.all(np.einsum("ij,ij->i", mesh.face_normals, -mesh.triangles_center) > 0)
    assert not np.any(mesh.face_normals[:,1] < -.9)
    assert not mesh.is_watertight


def test_round_wall_materials_and_conical_target():
    tube = wall_mesh(dict(shape="tube", radius=.002, outer_radius=.0024, height=.012, center=[0,0,0],
                          inner_coating_id=3, sections=20, axial_segments=3))
    inward = np.einsum("ij,ij->i", tube.face_normals[:,[0,2]], tube.triangles_center[:,[0,2]]) < -1e-8
    assert inward.sum() == 2*20*3
    np.testing.assert_array_equal(tube.face_attributes["coating_id"], np.where(inward,3,0))
    assert tube.is_volume
    post = wall_mesh(dict(shape="cone_post", radius=.003, stem_radius=.0008, cap_angle_deg=15,
                          height=.005, center=[0,0,0]))
    assert post.is_volume and post.bounds[1,1] == pytest.approx(.003*np.tan(np.deg2rad(15)))
    base = post.vertices[np.isclose(post.vertices[:,1],-.005)]
    assert np.linalg.norm(base[:,[0,2]],axis=1).max() == pytest.approx(.0008)


@pytest.mark.parametrize("direction", [[0,0,2], [1,2,-3]])
def test_nozzle_basis_and_physical_closed_back(direction):
    spec = dict(fluid=[], solids=[], emitters=[], stages=[dict(duration_s=.01)])
    nozzle(spec,"inlet",.0003,[0,0,0],direction,1.,.001)
    n,t = (np.asarray(spec["emitters"][0][k]) for k in ("normal","tangent"))
    np.testing.assert_allclose([np.dot(n,t), np.linalg.norm(n), np.linalg.norm(t)], [0,1,1], atol=1e-14)
    mesh = wall_mesh(spec["solids"][0])
    assert mesh.is_volume
    # A ray upstream from the emitter crosses the cavity back wall and then the outer cap.
    points, _, _ = mesh.ray.intersects_location([[0,0,0]], [-n])
    depths = np.sort(points @ -n)
    front = .6*.0003
    length = spec["solids"][0]["height"]
    np.testing.assert_allclose(depths, [front+length-spec["solids"][0]["cap_thickness_m"], front+length])


@pytest.mark.parametrize("theta", [30,90,140])
def test_bashforth_adams_matches_spherical_cap_and_gravity_flattens(theta):
    volume = 1.7e-8
    h,r,angle = sessile_equilibrium(volume,1000,0,.072,theta)
    assert np.pi*h*(3*r*r+h*h)/6 == pytest.approx(volume,rel=1e-7)
    assert angle == pytest.approx(theta,abs=1e-6)
    heavy_h,heavy_r,heavy_angle = sessile_equilibrium(volume,1000,9.81,.072,theta)
    assert heavy_h < h and heavy_r > r and heavy_angle < angle
    assert sessile_equilibrium(volume,1000,9.81,0,theta) == (None,None,None)


def test_compressed_pair_virial_includes_all_forces():
    paths = Paths()
    case,a = construct(paths, description(paths,"g1_cube_to_sphere"), "standard","base")
    phy = case["physics"]
    x = a["x_initial"]*.72
    result = central_stress(x, a["mass"], np.full(len(x),phy["rho0"]*1.01), phy)
    fields = [result["virial_"+k+"_Pa"] for k in ("compression","surface","repulsion")]
    # With zero deficit deadzone a compressed core retains a small attractive stress.
    assert fields[0] > 0 and -1e-5*fields[0] < fields[1] < 0 and fields[2] > 0
    s90 = central_stress(x,a["mass"],np.full(len(x),phy["rho0"]*1.01),
                         {**phy,"surface_support_ratio":2.5,"surface_deficit_deadzone":.05,
                          "surface_area_scale":15.058680721279503,"repulsion_cutoff_ratio":.90})
    assert s90["virial_surface_Pa"] == 0
    expanded = central_stress(1.15*a["x_initial"], a["mass"], None, phy)
    assert expanded["virial_surface_Pa"] < 0 and expanded["virial_repulsion_Pa"] == 0
    assert result["central_virial_pressure_Pa"] == pytest.approx(sum(fields))
    assert result["shell_to_core_density_ratio"] == pytest.approx(1)


def test_virial_uses_the_measured_repulsion_range():
    dx, rho0, modulus = .0004, 1000., 50000.
    mass = np.full(2, rho0*dx**3)
    x = np.array([[-.45*dx,0.,0.],[.45*dx,0.,0.]])
    phy = dict(diameter=dx, rho0=rho0, bulk_modulus=0., repulsion_modulus=modulus,
               surface_support_ratio=3., surface_smoothing=.05, surface_area_scale=4.67, surface_tension=0.)
    assert central_stress(x,mass,None,phy)["central_virial_pressure_Pa"] == 0.
    core = .5*(3*mass.sum()/(4*np.pi*rho0))**(1/3)
    force = modulus*dx**2*(1-.9)**2*(1+2*.9)/(3*.9**2)
    # The bond crosses the measuring ball along a diameter.
    measured = central_stress(x,mass,None,phy,repulsion_cutoff_ratio=1.)
    assert measured["central_virial_pressure_Pa"] == pytest.approx(force/(2*np.pi*core**2))


def test_capillary_feed_counts_only_water_that_enters_the_bore(tmp_path):
    dx, radius, mass = .0004, .0022, 6.4e-8
    case = {"physics": dict(diameter=dx, rho0=1000., gravity=-9.81, surface_tension=.070,
                            equilibrium_angles=[90.,30.])}
    probe = Probe(capillary, dict(radius_m=radius, entrance_y_m=-.0054, wall_thickness_m=.00045, coating_id=1),
                  case, SimpleNamespace(data={"mass": np.full(4,mass)}), tmp_path)
    x = np.array([[0.,0.,0.],[.0016,0.,0.],[.0005,-.0057,0.],[.004,0.,0.]])
    frame = SimpleNamespace(x=x, active_fluid=np.ones(4, bool))
    initial = probe.sample(0,frame)
    assert initial["tube_liquid_mass_kg"] == pytest.approx(2*mass)
    x[-1,1] -= dx
    pool_lower = probe.sample(1,frame)
    assert pool_lower["rise_m"] == pytest.approx(dx)
    assert pool_lower["tube_volume_height_change_m"] == 0.
    x[2,1] = -.0052
    fed = probe.sample(2,frame)
    assert fed["tube_volume_height_change_m"] == pytest.approx(mass/(1000.*np.pi*radius**2))


def test_preview_clock_uses_common_outer_times():
    t = np.arange(241)*.0005
    def panel(outer):
        return SimpleNamespace(tr=SimpleNamespace(t=t, outer=outer),vis={"preview_fps":24,"playback_s":5})
    long = panel(np.arange(len(t)))
    times = _playback_times([long],t[-1])
    assert len(times) == 120 and times[0] == 0 and times[-1] == t[-1] and np.isin(times,t).all()
    assert len(_playback_times([long, panel(np.arange(0,241,12))],t[-1])) == 21


def test_real_mesh_section_and_slab_exclude_foreground(tmp_path):
    paths = Paths()
    case, a = construct(paths, description(paths,"g1_capillary_tube"), "water_like","base")
    (tmp_path/"case_bundle").mkdir()
    save_json(tmp_path/"case_bundle/case.json",case)
    save_json(tmp_path/"run_meta.json",{"solver":"sphipc_cuda"})
    (tmp_path/"metrics.csv").write_text("rise_m\n0.0\n",encoding="utf-8")
    write_trajectory(tmp_path/"standard_trajectory",case,a,1,[Frame(0.,a["x_initial"])])
    p = Panels(tmp_path,1.)
    frame = p.tr.frame(0)
    fig,ax = plt.subplots()
    try:
        p.draw(ax,frame,"slice_xy",p.vis["bounds_m"])
        cuts = [c for c in ax.collections if isinstance(c,LineCollection)]
        assert len(cuts) == 1 and len(cuts[0].get_segments()) > 0
        assert not any(isinstance(c,PolyCollection) for c in ax.collections)
        pts = np.vstack([c.get_offsets() for c in ax.collections if isinstance(c,EllipseCollection)])
        expected = frame.x[:p.tr.nf][np.abs(frame.x[:p.tr.nf,2]) <= p.tr.info["dx_m"]]
        assert len(pts) == len(expected) < p.tr.nf
        np.testing.assert_allclose(np.sort(pts[:,1]), np.sort(expected[:,1])*1000)
        assert len(p.colors("speed",frame,0)) == p.tr.nf
    finally:
        plt.close(fig)


def test_coplanar_section_omits_triangulation_diagonal():
    x = np.array([[0,0,1],[1,0,1],[1,1,1],[0,1,1]],float)
    tri = np.array([[0,1,2],[0,2,3]])
    lines, faces = _section_segments(x,tri,1.,.1)
    assert len(lines) == len(faces) == 4
    np.testing.assert_allclose(np.linalg.norm(lines[:,1]-lines[:,0],axis=1),1.)


def test_collected_run_must_match_verified_backend_and_physical_clock(tmp_path, monkeypatch):
    case, arm, solver = "g1_cube_to_sphere", "standard", "sphipc_cuda"
    suite, run = tmp_path/"suite", tmp_path/"run"
    bundle = build(Paths(),case,arm,"base",suite/"bundles"/arm)
    shutil.copytree(bundle,run/"case_bundle")
    definition = dict(case_id=case,arms=[arm],baseline_arm=arm,resolution="base")
    save_json(suite/"suite_manifest.json",dict(status="verified",definition=definition,solvers=[solver],preflight={arm:True}))
    summary = dict(case=case,arm=arm,solver=solver,resolution="base",status="completed",final_time_s=.036)
    save_json(run/"summary.json",summary)
    meta = dict(status="completed", solver="sphipc_cpu", solver_version={"executable_sha256": "test"},
                case_sha256=fingerprint(read_json(bundle/"case.json")))
    save_json(run/"run_meta.json",meta)
    with pytest.raises(ValueError,match="verified input"):
        compare(suite,runs=[run])
    save_json(run/"run_meta.json",dict(meta,solver=solver))
    (run/"standard_trajectory").mkdir()
    np.save(run/"standard_trajectory/t_s.npy",[0.,.002])
    with pytest.raises(ValueError,match="physical window"):
        compare(suite,runs=[run])
    np.save(run/"standard_trajectory/t_s.npy", [0.,.036])
    save_json(run/"audit.json", {"passed": False})
    with pytest.raises(ValueError,match="independent geometry audit"):
        compare(suite,runs=[run])
    save_json(run/"audit.json", {"passed": True})
    verified = read_json(suite/"suite_manifest.json")
    save_json(suite/"suite_manifest.json", dict(verified, solvers=[solver, "sphipc_cpu"]))
    monkeypatch.setattr("sphbench.visuals.render", lambda *args, **kwargs: None)
    comparison = read_json(compare(suite, runs=[run])/"comparison_manifest.json")
    assert comparison["omitted_arms"] == []
    assert comparison["omitted_solvers"] == ["sphipc_cpu"]
