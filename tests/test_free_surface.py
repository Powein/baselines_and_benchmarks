import runpy
from types import SimpleNamespace

import numpy as np
import pytest

from sphbench.assets.fluid_sampler import sample_ellipsoid
from sphbench.cases import construct, description
from sphbench.io import Paths, read_json
from sphbench.ir import build, load_arrays, validate, verify_controls
from sphbench.probes import load_probes
from sphbench.probes_free_surface import _cycles, _ring_top, _surface_gap
from sphbench.trajectory import Frame


def test_projection_checks_distinguish_crossing_from_overflow_and_occlusion():
    checks = runpy.run_path(str(Paths().root / "scripts/common/check_projections.py"))
    # Slot 0 goes around the rim, then moves under the base. Slot 1 crosses
    # the disk despite finishing the step outside. Slot 2 overlaps in XY only.
    x = np.array([[[2., 3., 0.], [0., 1., 0.], [0., 1., 2.]],
                  [[1.5, -1., 0.], [1.5, -1., 0.], [0., .5, 2.]],
                  [[0., -1., 0.], [1.5, -1., 0.], [0., .5, 2.]]])
    stats = checks["floor_check"](x, np.arange(3.), 0., 2., 1.)
    assert stats["downward_crossings"] == 2
    assert stats["inside_floor_disk"] == stats["below_without_prior_rim"] == 1
    assert stats["min_crossing_radius_mm"] == pytest.approx(.75)
    view, inside = checks["pad_check"](x, [-1., 0., -1.], [1., 2., 1.])
    assert view[1, 2] and not inside[1, 2]
    assert inside[0, 1]


def test_meniscus_excludes_empty_sectors_and_requires_a_majority():
    heights = np.arange(1., 10.)
    sectors = np.arange(9)
    radii = np.ones(9)
    assert _ring_top(heights, radii, sectors, .5, 1.5) == 5.
    radii[-1] = 1.5
    assert _ring_top(heights, radii, sectors, .5, 1.5) is None


@pytest.mark.parametrize("name", ["g1_oscillating_drop", "g3_heavy_floater", "g3_drop_impact"])
def test_resolution_invariants_and_controls(tmp_path, name):
    paths = Paths()
    spec = read_json(paths.root / "suites" / (name+".json"))
    particles, totals = [], []
    for level in ("base", "standard", "fine"):
        bundles = [build(paths, name, arm, level, tmp_path / level / arm) for arm in spec["arms"]]
        control = verify_controls(bundles, spec["baseline_arm"], spec["varied_fields"],
                                  spec["expected_invariants"])
        case = validate(bundles[0])
        a = load_arrays(bundles[0], case)
        n = case["counts"]["liquid_slots"]
        particles.append(n)
        totals.append(a["mass"][:n].sum())
        if name == "g3_drop_impact":
            assert control["differences"]["soft_repellent"] == ["input.fixed.sha256"]
            soft = load_arrays(bundles[-1], validate(bundles[-1]))
            assert a["fixed"][n:].all()
            assert np.array_equal(soft["fixed"][n:], soft["x_ref"][n:, 1] == -.0072)
            assert len(np.unique(a["x_ref"][n:, 1])) >= 4
        if name == "g3_heavy_floater":
            assert np.all(a["tet_density"] > case["physics"]["rho0"])
            assert not np.any(a["fixed"][a["body_id"] == 2])
            tank = a["body_id"][a["surface"][:, 0]] == 1
            assert np.all(a["surface_material"][tank] == 0)
            r = case["probes"]["flotation"]["radius_m"]
            assert r**2*case["physics"]["rho0"]*9.81 < case["physics"]["surface_tension"]
    assert particles[0] < particles[1] < particles[2]
    np.testing.assert_allclose(totals, totals[0], rtol=1e-13)


def test_bed_and_pad_diagnostic_replays():
    p = Paths()
    folder = p.root/"cases/g3_soft_wet_ipc"
    bed = runpy.run_path(str(folder/"g3_heavy_floater.py"))["build_case"]("base", repellent_bed=True)
    m, a = construct(p, bed, "hydrophobic", "base")
    floor = np.all(np.isclose(a["x_ref"][a["surface"], 1], -.0048), axis=1)
    assert floor.sum() == 2 and np.array_equal(a["surface_material"] == 2, floor)
    assert m["physics"]["equilibrium_angles"][2] == 160. and m["stages"][0]["duration_s"] == .2
    thin = runpy.run_path(str(folder/"g3_drop_impact.py"))["build_case"]("base", thin_pad=True)
    m, a = construct(p, thin, "soft_repellent", "base")
    assert m["counts"]["fem_tetrahedra"] == 2592
    assert a["x_ref"][:, 1].min() == -.0018


@pytest.mark.parametrize("axes", [[1, 1], [0, 1, 1], [1, np.inf, 1]])
def test_ellipsoid_requires_three_radii(axes):
    with pytest.raises(ValueError, match="semiaxes"):
        sample_ellipsoid([0]*3, axes, .2)


def _scene(name, arm, tmp_path, times):
    paths = Paths()
    case, arrays = construct(paths, description(paths, name), arm, "base")
    data = dict(arrays, tri=arrays["surface"])
    nf = case["counts"]["liquid_slots"]
    probe, = load_probes(case, SimpleNamespace(data=data, nf=nf, t=times), tmp_path)
    return probe, arrays["x_ref"].copy(), np.ones(nf, bool)


def test_signed_quadrupole_and_rayleigh_scaling(tmp_path):
    periods = []
    for arm in ("standard", "high_gamma", "no_surface_tension"):
        p, x, mask = _scene("g1_oscillating_drop", arm, tmp_path, [0., .01])
        assert p.case["physics"]["gravity"] == 0. and len(x) == len(mask)
        initial = p.sample(0, Frame(0., x, active_fluid=mask))
        assert initial["axial_ratio"] == pytest.approx(1.55, rel=.02)
        periods.append(initial["rayleigh_period_s"])
        if arm == "no_surface_tension":
            assert initial["liquid_gas_energy_J"] == 0.
        else:
            assert initial["liquid_gas_energy_J"] > 0.
        compressed = x * [.5, np.sqrt(2), np.sqrt(2)]
        later = p.sample(1, Frame(.01, compressed, active_fluid=mask))
        assert initial["quadrupole"] > 0 > later["quadrupole"]
        assert p.summary["resolved_cycles"] == 0 and p.summary["measured_period_s"] is None
    assert periods[0] == pytest.approx(.019993, rel=.0001)
    assert periods[0]/periods[1] == pytest.approx(np.sqrt(2))
    assert periods[2] is None
    # Same-sign secondary peaks do not count, nor does a final unfinished ascent.
    times = [0., .1, .2, .3, .45, .5, .59, .7, .75]
    cycles = _cycles(times, [1., .4, .5, -.8, .5, -.3, .25, -.1, .05])
    np.testing.assert_allclose(cycles, [(.45, .5), (.14, .5)])


def test_flotation_requires_stable_surface_or_bed(tmp_path):
    p, x, mask = _scene("g3_heavy_floater", "hydrophobic", tmp_path, [0., .02, .04, .06, .08])
    bead = p.tr.data["body_id"] == 2
    x[bead, 1] -= .001
    for i, t in enumerate([0., .02, .04, .06, .08]):
        if i == 2:
            x[bead, 1] += -.00475-x[bead, 1].min()
        row = p.sample(i, Frame(t, x, active_fluid=mask))
        assert row["settled_floating"] == int(i == 1)
        assert row["settled_on_bed"] == int(i >= 3)
    assert p.summary["first_floor_s"] == .04


def test_full_drop_takeoff_requires_contact_and_connectivity(tmp_path):
    times = [0., .002, .007, .008, .009, .02]
    p, x, mask = _scene("g3_drop_impact", "rigid_repellent", tmp_path, times)
    v = np.zeros_like(x)
    n = len(mask)
    v[:n, 1] = .11
    for i, t in enumerate(times):
        a = x.copy()
        if i == 1:
            a[:n, 1] -= .00075
        if i == 2:
            a[:n, 1] -= .0004
        if i == 3:
            a[0, 1] += .006
        if i == 5:
            v[:n, 1] = -.01
        row = p.sample(i, Frame(t, a, v, active_fluid=mask))
        assert row["detached_intact"] == int(i >= 4)
        assert row["pad_deflection_m"] == 0.
    assert p.summary["first_one_dx_gap_s"] == .007
    assert p.summary["lift_off_s"] == .009 and p.summary["apex_s"] == .009
    assert p.summary["vertical_recovery_ratio"] == pytest.approx(.04)
    # Nearest point lies in a slanted face interior, away from all three nodes.
    triangle = np.array([[[0, 0, 0], [0, 0, 1], [1, 1, 0]]])*.001
    assert _surface_gap(np.array([[.0002, .0004, .0003]]), triangle, p.dx) == pytest.approx(.0002/np.sqrt(2))
