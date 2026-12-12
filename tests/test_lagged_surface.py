"""The optional CPU driver builds separately from the native solver."""
import os
from pathlib import Path
import subprocess

import numpy as np
import pytest

from sphbench.adapters.native import _stage_input
from sphbench.io import Paths
from sphbench.ir import load_arrays, validate


@pytest.fixture
def experiment(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts/wet_contact"))
    import lagged_surface
    return lagged_surface


def test_lagged_initial_state(experiment, tmp_path):
    bundle = experiment.bridge(Paths(), tmp_path / "case", .0002, .00005)
    m = validate(bundle)
    a = load_arrays(bundle, m)
    assert m["counts"]["liquid_slots"] == 27 and m["counts"]["fem_tetrahedra"] == 252
    assert not m["physics"]["adaptive_cfl"] and m["physics"]["max_step_retries"] == 0
    assert experiment.tip_gaps(m, a, [a["x_initial"]])[0] == pytest.approx(.0012)


@pytest.mark.parametrize("tension", [0., .072])
def test_lagged_matches_stock_and_null_control(experiment, tmp_path, tension):
    build = Paths().solver_root / "build/lagged"
    if not (build / ("lagged_surface.exe" if os.name == "nt" else "lagged_surface")).is_file():
        pytest.skip("Optional CPU lagged_surface driver is absent")
    bundle = experiment.bridge(Paths(), tmp_path / "case", .0002, .00005, tension)
    report = experiment.compare(build, bundle, tmp_path, (1, 2))
    assert [r["geometry"]["accepted_segments"] for r in report["runs"]] == [4, 4, 2, 2]
    stock = tmp_path / "stock"
    m = validate(bundle)
    _stage_input(bundle, stock, m, m["stages"][0])
    subprocess.run([build / "cpu/sphipc_benchmark_cpu", stock / "input", stock], check=True)
    joint, lagged, native = (np.fromfile(p / "accepted_x.f64", "<f8")
                             for p in (tmp_path / "joint_1", tmp_path / "lagged_1", stock))
    np.testing.assert_allclose(joint, native, rtol=0, atol=1e-13)
    if tension:
        assert np.max(abs(joint-lagged)) > 1e-10
    else:
        np.testing.assert_array_equal(joint, lagged)
