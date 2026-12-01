import numpy as np
import pytest
import meshio

from sphbench.cases import construct, description
from sphbench.io import Paths, read_json
from sphbench.metrics import endpoint_audit
from sphbench.review import export_review
from sphbench.trajectory import Frame, Trajectory, write_trajectory


def test_dynamic_slots_physical_time_and_review_roundtrip(tmp_path):
    p = Paths()
    m, a = construct(p, description(p, "smoke_drop"), "wet", "base")
    nf = m["counts"]["liquid_slots"]
    m["outflows"] = [{"kind": "outside_aabb"}]
    x = a["x_initial"]
    active = np.arange(nf) < 2
    changed = active.copy()
    changed[:3] = [False, True, True]
    frames = [Frame(0., x, active_fluid=active), Frame(.3, x+.003, active_fluid=active, outer=False),
              Frame(1., x+.01, active_fluid=changed)]
    dest = tmp_path / "standard_trajectory"
    with pytest.raises(ValueError, match="per-frame activity"):
        write_trajectory(dest, m, a, 3, frames)
    tr = Trajectory(write_trajectory(dest, m, a, 3, frames, ("active_fluid",)))
    assert isinstance(tr.data["x"], np.memmap)
    np.testing.assert_array_equal(tr.outer, [0, 2])
    sample = tr.at_time(.5)
    np.testing.assert_allclose(sample.x[1], x[1]+.005)
    np.testing.assert_allclose(sample.x[0], x[0]+.003)
    np.testing.assert_array_equal(sample.active_fluid, active)
    with pytest.raises(ValueError, match="outside"):
        tr.at_time(1.01)
    out = export_review(tmp_path, with_tets=True)
    first, last = read_json(out / "sequence_manifest.json")["frames"]
    assert (first["t_s"], last["t_s"]) == (0., 1.)
    header, body = (out / last["ply"]).read_bytes().split(b"end_header\n", 1)
    assert b"element vertex 2" in header
    rows = np.frombuffer(body, dtype=[("xyz", "<f8", 3), ("extra", "<f8", 5), ("id", "<i4")])
    np.testing.assert_array_equal(rows["id"], [1, 2])
    np.testing.assert_allclose(rows["xyz"], x[[1, 2]]+.01)
    assert np.isnan(rows["extra"]).all()
    np.testing.assert_allclose(meshio.read(out / last["vtu"]).cell_data["det_F"][0], 1.)
    obj = (out / last["obj"]).read_text(encoding="ascii")
    assert "usemtl pad_coat_0" in obj
    audit = endpoint_audit(tmp_path)
    assert audit["passed"] and audit["min_segment_det_F"] is None and audit["fluid_solid_ccd_hits"] is None
    export_review(tmp_path, stride=4)
    assert not list(out.glob("*.vtu"))


def test_bad_clock_does_not_publish_partial_trajectory(tmp_path):
    p = Paths()
    m, a = construct(p, description(p, "smoke_drop"), "wet", "base")
    x = a["x_initial"]
    dst = tmp_path / "standard_trajectory"
    with pytest.raises(ValueError, match="clock"):
        write_trajectory(dst, m, a, 2, [Frame(0., x), Frame(0., x)])
    assert not dst.exists()
