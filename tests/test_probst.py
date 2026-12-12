"""IR contract, finite difference and direct-solve controls for the free-fluid subset."""
from importlib.metadata import EntryPoint
from io import StringIO
from pathlib import Path
import subprocess

import numpy as np
import pytest

from sphbench import adapters
from sphbench.io import Paths, read_json
from sphbench.ir import build, load_arrays, validate
from sphbench.trajectory import Trajectory

try:
    import tomllib
except ImportError:
    import tomli as tomllib


PLUGIN = Path(__file__).resolve().parents[1] / "plugins/probst"


@pytest.fixture
def adapter(monkeypatch):
    monkeypatch.syspath_prepend(str(PLUGIN))
    monkeypatch.setenv("SPHBENCH_PROBST_THREADS", "2")
    monkeypatch.setenv("SPHBENCH_PROBST_SUBSTEPS", "1")
    with (PLUGIN/"pyproject.toml").open("rb") as f:
        entries = tomllib.load(f)["project"]["entry-points"]["sphbench.adapters"]
    monkeypatch.setattr(adapters, "entry_points", lambda group: [EntryPoint(k, v, group) for k, v in entries.items()])
    return adapters.adapters(Paths())["probst24_free"]


@pytest.fixture
def solver(adapter):
    if not adapter.exe.is_file():
        pytest.skip("build the optional Probst CPU executable for operator and integration tests")
    adapter.check_available()
    return adapter


def test_probst_errors_and_scope(adapter, tmp_path):
    adapter.exe = tmp_path/"missing"
    with pytest.raises(RuntimeError, match="SPHBENCH_PROBST_BIN"):
        adapter.check_available()
    assert not adapter.capabilities()["native_audit"]
    assert not adapter.capabilities()["wetting"]
    bundle = build(Paths(), "g1_sessile_drop", None, "base", tmp_path/"wall")
    with pytest.raises(ValueError, match="free-fluid"):
        adapter.prepare_input(bundle, tmp_path/"work")
    free = build(Paths(), "g1_cube_to_sphere", None, "base", tmp_path/"free")
    adapter.substeps = "0"
    with pytest.raises(ValueError, match="SUBSTEPS"):
        adapter.prepare_input(free, tmp_path/"work")


@pytest.mark.parametrize("arm", ["standard", "no_surface_tension", "high_viscosity"])
def test_probst_no_bundle_changes_or_fitting(adapter, tmp_path, arm):
    bundle = build(Paths(), "g1_cube_to_sphere", arm, "base", tmp_path/"case")
    m = validate(bundle)
    arrays = load_arrays(bundle, m)
    work = tmp_path/"work"
    adapter.prepare_input(bundle, work)
    mapping = read_json(work/"parameter_mapping.json")
    p, cfg = m["physics"], mapping["native"]
    assert mapping["hashes"] == m["hashes"] and m == validate(bundle)
    assert cfg["rho0"] == p["rho0"] and cfg["nu"] == p["nu"]
    assert cfg["h"] == .0004 and cfg["dt"] == .00025
    assert cfg["gamma"] == p["surface_tension"] and cfg["steps"] == 144
    initial = np.fromfile(work/"initial.bin", "<f8").reshape(2, -1, 3)
    np.testing.assert_array_equal(initial[0], arrays["x_initial"])
    np.testing.assert_array_equal(initial[1], arrays["v_initial"])
    np.testing.assert_allclose(arrays["mass"], cfg["rho0"]*cfg["h"]**3)
    np.zeros((2, 8*cfg["n"]), dtype="<f8").tofile(work/"frames.bin")
    assert adapter.last_accepted_time(bundle, work, tmp_path) == .00025
    with pytest.raises(ValueError, match="Incomplete"):
        adapter.export_standard_trajectory(bundle, work, tmp_path)


def _spline(x, spacing, radius):
    # Cardinal cubic B-spline in terms of truncated powers, including the self term.
    d = x[:, None] - x[None, :]
    width = radius/2
    r = np.linalg.norm(d, axis=2)
    q = r/width
    coeff = (spacing/width)**3/(4*np.pi)
    a = np.maximum(2-q, 0)
    b = np.maximum(1-q, 0)
    weight = coeff*(a**3-4*b**3)
    slope = coeff*(-3*a**2+12*b**2)/width
    return weight.sum(axis=1), d*(slope/np.where(r > 0, r, 1))[:, :, None]


def test_probst_operators(solver, tmp_path):
    h, rho0, dt, gamma, nu = .0004, 1000., .000125, .072, .0001
    rng = np.random.default_rng(317)
    x = h*(.79*(np.indices((3, 3, 3)).reshape(3, -1).T-1)+rng.normal(scale=.02, size=(27, 3)))
    v = rng.normal(scale=.02, size=x.shape)
    n = len(x)
    (tmp_path/"config.txt").write_text(f"{n} 1 1 500 {dt} {h} {rho0} {nu} {gamma} 0 .0001 .001\n")
    np.stack([x, v]).astype("<f8").tofile(tmp_path/"initial.bin")
    probe = subprocess.check_output([solver.exe, "--probe"], env=solver._env(), cwd=tmp_path, text=True)
    energy, alpha = map(float, probe.splitlines()[0].split())
    data = np.loadtxt(StringIO(probe), skiprows=1)
    f, rho, diag, star = data[:, :3], data[:, 3], data[:, 4], data[:, 5:]
    m = rho0*h**3
    area = np.pi*h*h/4
    eta, gp = _spline(x, h, 2*h)
    ns, gs = _spline(x, h, 3*h)
    assert ns.min() < 1 < ns.max()
    np.testing.assert_allclose(rho, rho0*eta, rtol=2e-14)
    np.testing.assert_allclose(f.sum(axis=0), 0., atol=2e-19)
    np.testing.assert_allclose(np.cross(x, f).sum(axis=0), 0., atol=2e-22)

    def reference(y):
        c = np.maximum(1-_spline(y, h, 3*h)[0], 0)
        z = np.hypot(c, .05)
        s = c/z
        return gamma*area*(z-.05).sum(), gamma*area*np.einsum("ij,ijk->ik", s[:, None]+s[None, :], gs)

    # Energy gradient and local trace of d(F - target(F))/dF at frozen kernel gradients.
    assert energy == pytest.approx(reference(x)[0], rel=1e-13, abs=0)
    delta = h*1e-5
    fd = np.empty_like(f)
    trace = np.zeros(n)
    for i, k in np.ndindex(n, 3):
        shift = np.zeros_like(x)
        shift[i, k] = delta
        ep, fp = reference(x+shift)
        em, fm = reference(x-shift)
        fd[i, k] = (em-ep)/(2*delta)
        trace[i] += 1-(fp[i, k]-fm[i, k])*dt**2/(2*m*delta)
    np.testing.assert_allclose(f, fd, rtol=1e-7, atol=2e-14)
    assert alpha == pytest.approx(3/trace.max(), rel=2e-9)

    # Apply the pressure operator to one Pa at a time.
    for i, p in enumerate(np.eye(n)):
        u = -dt/rho0*np.einsum("ij,ijk->ik", p[:, None]+p[None, :], gp)
        assert diag[i] == pytest.approx(-dt*((u[i]-u)*gp[i]).sum(), rel=1.e-12, abs=0)

    # Assemble the independent dense implicit viscosity system in SI.
    mat = np.eye(n*3)
    for i, j in np.ndindex(n, n):
        d = x[i]-x[j]
        block = (dt*10*(rho0*nu)*m/(rho[i]*rho[j]*(d@d+.01*(2*h)**2)))*np.outer(gp[i, j]/h**3, d)
        ii, jj = slice(3*i, 3*i+3), slice(3*j, 3*j+3)
        mat[ii, ii] -= block
        mat[ii, jj] += block
    np.testing.assert_allclose(star, np.linalg.solve(mat, v.ravel()).reshape(n, 3), atol=1.e-10)


def test_probst_joint_predicted_position_step(solver, tmp_path):
    """A tight solve distinguishes Eq. 22 from an explicit force or fully moved gradients."""
    h, rho0, dt, gamma = .0004, 1000., .00025, .072
    rng = np.random.default_rng(517)
    x = h*(.98*(np.indices((4, 4, 4)).reshape(3, -1).T-1.5)+rng.normal(scale=.01, size=(64, 3)))
    v = rng.normal(scale=.01, size=x.shape)
    n = len(x)
    (tmp_path/"config.txt").write_text(f"{n} 1 1 500 {dt} {h} {rho0} 0 {gamma} 0 1e-11 1e-11\n")
    np.stack([x, v]).astype("<f8").tofile(tmp_path/"initial.bin")
    subprocess.run([solver.exe], env=solver._env(), cwd=tmp_path, check=True)
    frame = np.fromfile(tmp_path/"frames.bin", "<f8").reshape(2, 8*n)[1]
    y, u = frame[:6*n].reshape(2, n, 3)
    rho, p = frame[6*n:].reshape(2, n)
    np.testing.assert_allclose(y, x+dt*u, atol=1e-16, rtol=0)
    np.testing.assert_allclose(rho, rho0*_spline(y, h, 2*h)[0], rtol=2e-14)
    eta, gp = _spline(x, h, 2*h)
    error = 1-eta-dt*np.einsum("ijk,ijk->i", u[:, None]-u[None, :], gp)
    assert 0 == p.min() < p.max()
    assert error.min() > -1e-9 and abs(error[p > 0]).max() < 1e-9
    fp = -h**3*np.einsum("ij,ijk->ik", p[:, None]+p[None, :], gp)
    c = np.maximum(1-_spline(y, h, 3*h)[0], 0)
    s = c/np.hypot(c, .05)
    gs = _spline(x, h, 3*h)[1]
    fst = gamma*np.pi*h*h/4*np.einsum("ij,ijk->ik", s[:, None]+s[None, :], gs)
    np.testing.assert_allclose(rho0*h**3*(u-v)/dt, fp+fst, atol=2.e-15, rtol=0)


@pytest.mark.parametrize("arm", ["standard", "no_surface_tension"])
def test_probst_end_to_end(solver, tmp_path, arm, monkeypatch):
    from sphbench.runner import execute
    monkeypatch.setenv("SPHBENCH_PROBST_SUBSTEPS", "2")
    bundle = build(Paths(), "g1_cube_to_sphere", arm, "base", tmp_path/"case", window_s=.0005)
    run = execute(Paths(), bundle, solver.solver_id, tmp_path, preview=False, timeout_s=30)
    summary = read_json(run/"summary.json")
    assert summary["status"] == "completed" and summary["outer_frames"] == 2
    assert summary["active_liquid_mass_drift_rel"] == 0 and summary["geometry_audit_passed"] is None
    assert summary["final_core_minus_rim_pressure_Pa"] is None
    assert summary["final_central_virial_pressure_Pa"] is None
    assert summary["final_laplace_pressure_Pa"] is None
    tr = Trajectory(run/"standard_trajectory")
    np.testing.assert_array_equal(tr.t, [0., .00025, .0005])
    log = np.genfromtxt(run/"native_raw/steps.csv", names=True, delimiter=",")
    assert len(log) == 4
    if arm == "standard":
        assert np.min(log["jacobi"]) > 0 and np.linalg.norm(tr.frame(2).v) > 0
        np.testing.assert_allclose(tr.frame(2).v.sum(axis=0), 0., atol=2.e-13)
    else:
        np.testing.assert_array_equal(tr.frame(2).x, tr.frame(0).x)
        np.testing.assert_array_equal(tr.frame(2).v, 0.)
