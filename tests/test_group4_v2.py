from types import SimpleNamespace

import numpy as np
import pytest
from scipy.spatial.distance import pdist
import trimesh

from sphbench.adapters.native import fluid_clearance
from sphbench.assets.geometry import quality
from sphbench.cases import construct, description
from sphbench.io import Paths, read_json
from sphbench.ir import stage_steps, verify_controls, write_bundle
from sphbench.probes import load_probes
from sphbench.probes_group4 import _falling_drops
from sphbench.review import export_review
from sphbench.trajectory import Frame, write_trajectory


@pytest.fixture(scope="module")
def scene():
    paths = Paths()
    spec = description(paths, "g4_sponge_squeeze_v2")
    return (spec, *construct(paths, spec, "with_surface_tension", "base"))


def test_v2_controlled_cycle_and_rain(scene, tmp_path):
    s, m, a = scene
    paths = Paths()
    suite = read_json(paths.root/"suites/g4_sponge_squeeze_v2.json")
    on = write_bundle(tmp_path/"on", m.copy(), a)
    off = write_bundle(tmp_path/"off", *construct(paths, s, "no_surface_tension", "base"))
    control = verify_controls([on, off], suite["baseline_arm"], suite["varied_fields"], suite["expected_invariants"])
    assert control["differences"]["no_surface_tension"] == ["physics.surface_tension"]
    assert m["physics"]["surface_tension"] == .072 and m["physics"]["rho0"] == 1000.
    radii = np.concatenate([np.full(len(g["centers"]), g["radius"]) for g in s["fluid"]])
    centers = np.vstack([g["centers"] for g in s["fluid"]])
    ii, jj = np.triu_indices(len(centers), 1)
    assert np.all(pdist(centers) > radii[ii]+radii[jj])
    nf = m["counts"]["liquid_slots"]
    assert 60000 <= nf <= 90000 and len(centers) > 160
    assert a["mass"][:nf].sum() == pytest.approx(1000.*4*np.pi/3*np.sum(radii**3))
    assert all(stage_steps(st) > 0 for st in m["stages"])
    velocity = np.array([st["prescribed_supports"][0]["velocity"][1] for st in m["stages"]])
    durations = np.array([st["duration_s"] for st in m["stages"]])
    changes = np.r_[0, np.flatnonzero(np.diff(velocity))+1]
    np.testing.assert_allclose(velocity[changes], [0., -.45, 0., .30, 0.])
    np.testing.assert_allclose(np.add.reduceat(durations, changes), [.060, .070, .060, .052, .094])
    travel = np.add.reduceat(velocity*durations, changes)
    np.testing.assert_allclose(travel, [0., -.0315, 0., .0156, 0.])


def test_v2_closed_geometry_material_and_topology(scene):
    _, m, a = scene
    meshes = {}
    for g in m["groups"]:
        if g["kind"] == "fluid":
            continue
        nodes = slice(g["start"], g["start"]+g["count"])
        mask = a["body_id"][a["surface"][:, 0]] == g["id"]
        tri = a["surface"][mask]-g["start"]
        mesh = trimesh.Trimesh(a["x_ref"][nodes], tri)
        mesh.remove_unreferenced_vertices()
        meshes[g["name"]] = mesh
        if g["kind"] == "wall":
            assert a["fixed"][nodes].all()
        elif g["name"] == "platen":
            np.testing.assert_array_equal(a["fixed"][nodes], a["x_ref"][nodes, 1] >= .096-1e-12)
        else:
            assert not a["fixed"][nodes].any() and mesh.is_volume and mesh.body_count == 1
            tets = a["tets"][a["body_id"][a["tets"][:, 0]] == g["id"]] - g["start"]
            assert quality(a["x_ref"][nodes], tets)["min_mean_ratio"] > .04
            if g["name"].startswith("duck"):
                assert a["mass"][nodes].sum()/mesh.volume == pytest.approx(400.)
                assert {m["physics"]["equilibrium_angles"][i] for i in a["surface_material"][mask]} == {37.}
    assert (2-meshes["sponge"].euler_number)//2 >= 35
    assert meshes["wire_screen"].is_volume and meshes["wire_screen"].euler_number == 2-2*121
    assert np.allclose(meshes["glass_front"].vertices[:, 2], .046)
    assert meshes["glass_front"].area == pytest.approx(.092**2)
    chamber = trimesh.util.concatenate([meshes["chamber"], meshes["glass_front"]])
    chamber.merge_vertices()
    assert chamber.is_watertight and chamber.is_winding_consistent and chamber.volume < 0.
    assert m["counts"]["fem_tetrahedra"] == m["counts"]["collision_tetrahedra"]
    assert 18000 <= m["counts"]["fem_tetrahedra"] <= 26000


def test_v2_probes_track_separate_ducks_screen_and_round_pool(scene):
    _, m, a = scene
    nf = m["counts"]["liquid_slots"]
    tr = SimpleNamespace(data=dict(a, tri=a["surface"], tet=a["tets"]))
    probes = load_probes(m, tr, None)
    x = a["x_initial"].copy()
    active = np.zeros(nf, bool)
    active[:5] = True
    # One point inside the circular pool, one in a corner of its bounding square.
    x[:3] = [[0., .002, 0.], [.022, .002, .022], [0., .037, 0.]]
    for i, name in enumerate(("duck_large", "duck_small"), start=3):
        faces = probes[-1].faces(name)
        tri = x[faces]
        x[i] = tri[tri[:, :, 1].mean(axis=1).argmax()].mean(axis=0) + [0., .0003, 0.]
    def sample(t):
        frame = Frame(t, x, np.zeros_like(x), None, active, True, 0)
        return {k: v for probe in probes for k, v in probe.sample(0, frame).items()}
    first = sample(0.)
    assert first["well_water_kg"] == pytest.approx(a["mass"][0])
    assert first["outside_chamber_water_kg"] == pytest.approx(a["mass"][1])
    assert first["sponge_above_screen_compression"] == pytest.approx(0.)
    for i, name in enumerate(("duck_large", "duck_small"), start=3):
        assert first[name+"_upper_skin_water_kg"] == pytest.approx(a["mass"][i])
        assert abs(first[name+"_com_lift_m"]) < 1e-12
    active[5] = True
    x[5] = [.04568/11, .05721, 0.]
    x[2,1] = .031
    assert sample(.001)["first_midplane_drainage_kg"] == pytest.approx(a["mass"][2])
    assert sample(.002)["first_midplane_drainage_kg"] == pytest.approx(a["mass"][2])
    assert sample(.005)["duck_large_resident_above_lip_kg"] == pytest.approx(a["mass"][3])
    x[3, 1] += .004
    x[5, 1] = .030
    released = sample(.006)
    assert released["duck_large_resident_above_lip_kg"] == 0.
    assert released["screen_resident_then_midplane_kg"] == pytest.approx(a["mass"][5])
    x[3, 1] -= .004
    assert sample(.007)["duck_large_resident_above_lip_kg"] == 0.
    foam = next(g for g in m["groups"] if g["name"] == "sponge")
    nodes = slice(foam["start"], foam["start"]+foam["count"])
    crest = m["probes"]["sponge_squeeze"]["rack_top_y_m"]
    y0 = a["x_ref"][nodes, 1]-crest
    x[nodes, 1] = crest+.50*y0
    compressed = sample(.008)
    assert compressed["sponge_above_screen_compression"] == pytest.approx(.50)
    assert compressed["sponge_core_compression"] == pytest.approx(.50)
    assert compressed["sponge_green_strain_rms"] == pytest.approx(.375)
    x[nodes, 1] = crest+.75*y0
    recovered = sample(.009)
    assert recovered["sponge_recovered_fraction"] == pytest.approx(.50)
    assert recovered["sponge_above_screen_recovered_fraction"] == pytest.approx(.50)
    assert recovered["sponge_core_recovered_fraction"] == pytest.approx(.50)


def test_detached_drops_exclude_feed_column_and_wall_spray():
    dx = .00066
    cluster = dx*np.array([[0,0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1]])
    column = np.array([[0., .0215+i*dx, 0.] for i in range(36)])
    x = np.vstack((cluster+[.008,.034,0.], cluster+[-.008,.034,0.], cluster+[.045,.034,0.], column))
    result = _falling_drops(x, np.ones(len(x)), dx, dict(rack_bottom_y_m=.05743))
    assert result == dict(detached_fall_clusters=2, detached_fall_water_kg=12., largest_detached_fall_kg=6.)


def test_v2_review_glass_and_signed_clearance(scene, tmp_path):
    _, m, a = scene
    nf = m["counts"]["liquid_slots"]
    f = Frame(0., a["x_initial"], a["v_initial"], None, np.ones(nf, bool), True, 0)
    write_trajectory(tmp_path/"standard_trajectory", m, a, 1, iter([f]))
    review = export_review(tmp_path, with_tets=True)
    manifest = read_json(review/"sequence_manifest.json")
    assert set(manifest["frames"][0]) >= {"ply","obj","vtu"}
    assert "g glass_front_coat_6" in (review/manifest["frames"][0]["obj"]).read_text()
    assert "d 0.06500" in (review/"coatings.mtl").read_text().split("newmtl glass_front_coat_6")[1]
    # Global gap must find a face interior, and change sign for embedded water.
    gap = fluid_clearance(m, a)
    assert .0005 < gap < .002
    duck = next(g for g in m["groups"] if g["name"] == "duck_small")
    tet = a["tets"][a["body_id"][a["tets"][:, 0]] == duck["id"]][0]
    modified = dict(a, x_initial=a["x_initial"].copy(), active_initial=np.arange(nf) == 0)
    modified["x_initial"][0] = a["x_ref"][tet].mean(axis=0)
    assert fluid_clearance(m, modified) < 0.
