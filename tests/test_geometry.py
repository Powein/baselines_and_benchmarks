import gzip
import hashlib
import numpy as np
import pytest
import trimesh

from sphbench.assets import fluid_sampler as f
from sphbench.assets.geometry import box_tets, exterior, quality, subdivide, volumes
from sphbench.assets.registry import Registry
from sphbench.io import Paths, save_json


def test_conforming_p1_subdivision_and_positive_skin():
    x, tet = box_tets([0, 0, 0], [1, 2, 3])
    px, children = subdivide(x, tet)
    assert len(tet) == 6 and len(children) == 48 and len(px) == 27
    np.testing.assert_allclose(volumes(px, children).reshape(-1, 8).sum(axis=1), volumes(x, tet))
    assert trimesh.Trimesh(px, exterior(children), process=False).is_volume
    assert quality(px, children)["volume_m3"] == pytest.approx(6.)
    with pytest.raises(ValueError, match="volume"):
        quality(px, children[:, [1, 0, 2, 3]])
    with pytest.raises(ValueError, match="altitude"):
        quality(px, children, min_altitude_m=2)


@pytest.mark.parametrize("sampler,kwargs,volume", [
    (f.sample_box, dict(bounds=[[0]*3, [1]*3]), 1.),
    (f.sample_sphere, dict(center=[0]*3, radius=.5), np.pi/6),
    (f.sample_cylinder, dict(center=[0]*3, radius=.5, height=.6), np.pi*.25*.6),
    (f.sample_bridge, dict(center=[0]*3, radius=.5, neck_radius=.25, height=.6), np.pi*.6*(.25**2 + 2*.25**2/3 + .25**2/5)),
])
def test_primitive_masses_across_spacings(sampler, kwargs, volume):
    for dx in (.12, .22):
        s = sampler(**kwargs, dx=dx)
        assert s.particle_mass(1000)*len(s.x) == pytest.approx(1000*volume)


def test_clearance_interior_bath_and_masked_film():
    mesh = trimesh.creation.box(extents=[1, 1, 1])
    inside = f.sample_in_mesh_sdf(mesh, .2, .14)
    assert len(inside.x) and (f.signed_distance(mesh, inside.x) >= .14).all()
    bath = f.sample_bath_avoiding_solids([[-.9]*3, [.9]*3], [mesh], .2, .12)
    assert len(bath.x) and (f.signed_distance(mesh, bath.x) <= -.12).all()
    film = f.sample_surface_film(mesh, mesh.face_normals[:, 1] > .9, .3, .15, .05)
    gap = -f.signed_distance(mesh, film.x)
    assert len(film.x) and (gap >= .05).all() and (gap <= .35).all()
    assert np.unique(film.x[:, 1]).size == 2
    assert (film.x[:, 1] > .5).all()
    with pytest.raises(ValueError, match="nonnegative"):
        f.sample_bath_avoiding_solids(mesh.bounds, [], .2, -.1)


def test_shape_quality_rejects_sliver():
    x = np.array([[0., 0, 0], [1., 0, 0], [0, 1., 0], [.4, .4, 1e-5]])
    with pytest.raises(ValueError, match="mean-ratio"):
        quality(x, np.array([[0, 1, 2, 3]]), min_mean_ratio=.04)


def test_offline_registry_repairs_normalizes_caches_and_detects_tampering(tmp_path, monkeypatch):
    for name in ("pymeshfix", "tetgen", "pymeshlab", "fast_simplification"):
        pytest.importorskip(name)
    root = tmp_path / "project"
    (root / "assets").mkdir(parents=True)
    mesh = trimesh.creation.box(extents=[1, 2, 3])
    mesh.update_faces(np.arange(len(mesh.faces)) != 0)
    assert not mesh.is_watertight
    raw = mesh.export(file_type="ply")
    archive = tmp_path / "box.ply.gz"
    archive.write_bytes(gzip.compress(raw))
    entry = dict(file="box.ply", url=archive.as_uri(), archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
                 sha256=hashlib.sha256(raw).hexdigest(), normalize=dict(rotate_xyz_deg=[0, 0, 0], height_m=.02, anchor="bottom_center"),
                  variants=dict(base=dict(surface_faces=80, max_volume_m3=1e-8, radius_edge_ratio=1.6, min_altitude_m=1e-6, element="p1")))
    save_json(root / "assets/manifest.json", {"assets": {"box": entry}})
    monkeypatch.setenv("SPHBENCH_ASSETS_ROOT", str(tmp_path / "large_disk"))
    registry = Registry(Paths(root))
    folder = registry.prepare("box", "base")
    assert folder.is_relative_to(tmp_path / "large_disk")
    with np.load(folder / "mesh.npz") as data:
        assert "tet10" not in data and len(data["tets"]) > 0
        assert np.ptp(data["x"][:, 1]) == pytest.approx(.02)
        assert data["x"][:, 1].min() == pytest.approx(0)
    assert registry.prepare("box", "base") == registry.verify("box", "base")
    with (folder / "mesh.npz").open("ab") as stream:
        stream.write(b"x")
    with pytest.raises(ValueError, match="verification"):
        registry.verify("box", "base")
    registry.raw("box").write_bytes(b"bad")
    with pytest.raises(ValueError, match="hash mismatch"):
        registry.fetch("box")
