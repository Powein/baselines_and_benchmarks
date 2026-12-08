import gzip

import hashlib

import numpy as np

import pytest

import trimesh

from sphbench.assets import fluid_sampler as f

from sphbench.assets.geometry import box_tets, elevate, exterior, quality, volumes

from sphbench.assets.registry import Registry

from sphbench.io import Paths, save_json

def test_shared_p2_edges_and_positive_skin():
    x, tet = box_tets([0, 0, 0], [1, 2, 3])
    px, children, macro = elevate(x, tet)
    assert len(macro) == 6 and len(children) == 48 and len(px) == 27
    np.testing.assert_allclose(volumes(px, children).reshape(-1, 8).sum(axis=1), volumes(x, tet))
    assert trimesh.Trimesh(px, exterior(children), process=False).is_volume
    assert quality(px, children)["volume_m3"] == pytest.approx(6.)
    with pytest.raises(ValueError, match="volume"):
        quality(px, children[:, [1, 0, 2, 3]])
    with pytest.raises(ValueError, match="altitude"):
        quality(px, children, min_altitude_m=2)
