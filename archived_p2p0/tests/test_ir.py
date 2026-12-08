import shutil

import numpy as np

import pytest

from sphbench.adapters import adapters

from sphbench.cases import construct, description

from sphbench.io import Paths, fingerprint, read_json, save_json

from sphbench.ir import build, validate, verify_controls, write_bundle

from sphbench.runner import suite

def test_rejects_inconsistent_p2_connectivity_before_publishing(tmp_path):
    p = Paths()
    m, a = construct(p, description(p, "smoke_drop"), "wet", "base")
    a["tet10"][0, [4, 5]] = a["tet10"][0, [5, 4]]
    target = tmp_path / "invalid"
    with pytest.raises(ValueError, match="tet10"):
        write_bundle(target, m, a)
    assert not target.exists()
