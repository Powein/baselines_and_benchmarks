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

def test_rotation_precedes_translation_for_p2_grip():
    spec = dict(shape="box", lo=[0,0,0], hi=[.001,.002,.003], cells=[1,1,1],
                rotate_xyz_deg=[0,0,180], translate_m=[.01,.02,0])
    x, cells, macro, tri = solid_geometry(spec, "p2p0", None)
    np.testing.assert_allclose(x.min(axis=0), [.009,.018,0], atol=1e-16)
    np.testing.assert_allclose(x.max(axis=0), [.01,.02,.003])
    assert len(cells) == 8*len(macro) and len(tri) and volumes(x,cells).min() > 0

def test_ball_linear_and_quadratic_experiments_share_the_actual_collision_mesh():
    paths = Paths()
    spec = description(paths, "g3_wet_soft_balls_collision", "standard")
    linear, a = construct(paths, spec, "thin_liquid", "standard")
    quadratic, b = construct(paths, spec, "p2_thin_liquid", "standard")
    assert linear["counts"]["fem_tetrahedra"] == 8*quadratic["counts"]["fem_tetrahedra"] == 6144
    assert "tet10" not in a and len(b["tet10"]) == 768
    for field in a:
        np.testing.assert_array_equal(a[field], b[field])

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
