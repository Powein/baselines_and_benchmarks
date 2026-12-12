"""Qiao wetting adapter. Real GPU integration is opt-in."""
from importlib.metadata import EntryPoint
import os
from pathlib import Path

import numpy as np
import pytest

from sphbench import adapters
from sphbench.io import Paths, read_json
from sphbench.ir import build, load_arrays, validate
from sphbench.runner import execute
from sphbench.trajectory import Trajectory

try:
    import tomllib
except ImportError:
    import tomli as tomllib


@pytest.fixture
def plugin(tmp_path, monkeypatch):
    root = Path(__file__).resolve().parents[1]/"plugins/qiao"
    monkeypatch.syspath_prepend(str(root))
    with (root/"pyproject.toml").open("rb") as f:
        entries = tomllib.load(f)["project"]["entry-points"]["sphbench.adapters"]
    monkeypatch.setattr(adapters, "entry_points", lambda group: [EntryPoint(k, v, group) for k, v in entries.items()])
    import sphbench_qiao
    case = build(Paths(), "g1_sessile_drop", "angle_60", "base", tmp_path/"drop", .00032)
    return sphbench_qiao, case


def test_plate_mapping(plugin):
    qiao, case = plugin
    m = validate(case)
    arrays = load_arrays(case, m)
    q = qiao.parameters(m, arrays)
    assert q["substeps"] == 52 and q["substep_s"] <= .062*q["cohesion_radius_m"]/10
    assert q["alpha_adh"] == .75 and q["eos_bulk_Pa"] == 100000
    assert q["ghost_extent_xz"] == [72,72]
    assert q["liquid_mass_per_particle_kg"] == arrays["mass"][0]
    assert q["liquid_mass_per_particle_kg"] != q["ghost_mass_kg"]
    m["external_baselines"] = dict(qiao=dict(qiao26=dict(dt_divisor=2)))
    m["physics"]["equilibrium_angles"][0] = 120
    half = qiao.parameters(m, arrays)
    assert half["alpha_adh"] == pytest.approx(.25)
    assert half["substep_s"] == q["substep_s"]/2
    assert validate(case)["physics"]["equilibrium_angles"] == [60]


def test_unavailable(plugin, monkeypatch, tmp_path):
    monkeypatch.setenv("SPHBENCH_QIAO_BIN", str(tmp_path/"missing"))
    with pytest.raises(FileNotFoundError, match="SPHBENCH_QIAO_BIN"):
        adapters.adapters(Paths())["qiao26"].check_available()


@pytest.mark.parametrize("angle", [60.,90.,120.])
def test_axisymmetric_reference_zero_gravity(angle, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]))
    from scripts.qiao.summarize import meridian
    radius = .002
    theta = np.deg2rad(angle)
    h = radius*(1-np.cos(theta))
    volume = np.pi*h**2*(3*radius-h)/3
    case = dict(physics=dict(equilibrium_angles=[angle], rho0=1000, gravity=0, surface_tension=.072))
    ref = dict(initial_kg=volume*1000, final_ba_height_m=h, final_ba_footprint_m=radius*np.sin(theta))
    r, y, v = meridian(case, ref)
    np.testing.assert_allclose(r**2+(y+radius*np.cos(theta))**2, radius**2, rtol=1e-8, atol=0)
    assert np.all(np.diff(v) > 0)


@pytest.mark.parametrize("change", ["mass","normal","motion","coating","diagonal","support","step"])
def test_reject_unsupported_ir(plugin, change):
    qiao, case = plugin
    m = validate(case)
    a = load_arrays(case, m, mmap=False)
    if change == "mass":
        a["mass"][0] *= .99
    if change == "normal":
        a["x_initial"][-1, 1] += .001
    if change == "motion":
        a["v_initial"][-2, 0] = 1.
    if change == "coating":
        a["surface_material"][0] = 1
    if change == "diagonal":
        a["surface"][0] = a["surface"][1]
    if change == "support":
        m["stages"][0]["prescribed_supports"] = [dict(body="plate")]
    if change == "step":
        m["external_baselines"] = dict(qiao=dict(qiao26=dict(dt_divisor=0)))
    with pytest.raises(ValueError):
        qiao.parameters(m, a)


def test_moment_to_work_of_adhesion(plugin):
    qiao, case = plugin
    m = validate(case)
    q = qiao.parameters(m, load_arrays(case,m))
    # Exact Gaussian quadrature on both cubic intervals, using the normalized 3D kernel.
    nodes, weights = np.polynomial.legendre.leggauss(5)
    x = np.r_[.25*(nodes+1), .25*(nodes+3)]
    w = np.tile(weights/4, 2)
    shape = np.where(x < .5, 1-6*x*x*(1-x), 2*(1-x)**3)
    assert 32*np.dot(w, x*x*shape) == pytest.approx(1.)
    moment = q["cohesion_radius_m"]*32*np.dot(w, x**3*shape)
    assert moment == pytest.approx(q["M1_m"], rel=1e-13)
    pair = (8*q["sigma_N_m"]/moment)*q["alpha_adh"]
    assert pair*moment/4 == pytest.approx(.072*(1+np.cos(np.pi/3)))


@pytest.mark.skipif(not os.environ.get("SPHBENCH_QIAO_BIN"), reason="optional Qiao CUDA binary")
def test_cuda_endpoints_and_replay(plugin, tmp_path):
    qiao, case = plugin
    run = execute(Paths(), case, "qiao26", tmp_path/"r", preview=False)
    tr = Trajectory(run/"standard_trajectory")
    audit = read_json(run/"audit.json")
    assert len(tr.t) == 53 and tr.outer.tolist() == [0,52]
    assert audit["passed"] and audit["fluid_solid_ccd_hits"] == 0 and audit["mass_budget_passed"]
    assert audit["stages"][0]["accepted_segments"] == 52 and audit["tet_inversion_failures"] is None
    assert not np.allclose(tr.data["v"][1], (tr.data["x"][1]-tr.data["x"][0])/tr.t[1])
    job = run/"native_raw/advance"
    with (job/"accepted_v.f64").open("ab") as f:
        f.write(b"!")
    m = validate(case)
    with pytest.raises(ValueError, match="stream size"):
        next(qiao.frames(job, m, load_arrays(case,m)))
