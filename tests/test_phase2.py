import csv
import subprocess

import numpy as np
import pytest

from sphbench.adapters import adapters
from sphbench.cases import catalog, construct, description
from sphbench.io import Paths, read_json, save_json
from sphbench.ir import build, load_arrays, validate, verify_controls, write_bundle
from sphbench.metrics import measure
from sphbench.runner import execute
from sphbench.trajectory import Frame, Trajectory, write_trajectory
from sphbench.probes import comparison_columns, load_probes


@pytest.mark.parametrize("backend", ["cpu", "cuda"])
def test_native_jet_recycles_at_same_boundary(tmp_path, backend):
    p = Paths()
    native = adapters(p)["sphipc_"+backend]
    if not native.exe.is_file():
        pytest.skip(f"{backend} executable unavailable")
    if backend == "cuda":
        try:
            native.check_available()
        except (RuntimeError, OSError, subprocess.SubprocessError) as exc:
            pytest.skip(f"CUDA device unavailable: {exc}")
    s = description(p, "smoke_drop")
    s["physics"].update(gravity=0., surface_tension=0.)
    s["fluid"] = [dict(name="pool", shape="reserve", slots=2, parking_m=[.05,.05,.05])]
    s["stages"] = [dict(name="jet", dt_s=.0005, duration_s=.002)]
    s["emitters"] = [dict(shape="disk", origin=[0,.01,0], normal=[0,1,0], tangent=[1,0,0],
                          p1=.0001, p2=0., velocity=[0,1,0], t_start=0., t_end=.0015, spacing=.0005,
                          clearance=.0003, recycle=1, pool="pool")]
    s["outflows"] = [dict(kind="outside_aabb", min=[-.01,0,-.01], max=[.01,.0104,.01], t_start=0., t_end=.002)]
    b = write_bundle(tmp_path/"jet", *construct(p, s, "wet", "base"))
    run = execute(p, b, native.solver_id, tmp_path/"runs", preview=False)
    tr = Trajectory(run/"standard_trajectory")
    audit = read_json(run/"audit.json")
    assert audit["passed"] and audit["mass_budget_passed"]
    assert [audit[k] for k in ("spawned_particles", "despawned_particles", "max_active_particles")] == [3,3,1]
    assert audit["upper_aabb_exits"] == 3
    assert [audit[k] for k in ("spawn_clearance_failures","fluid_solid_ccd_hits","solid_solid_ccd_hits","tet_inversion_failures")] == [0]*4
    assert audit["spawned_kg"] == pytest.approx(audit["despawned_kg"]) and audit["final_kg"] == 0
    np.testing.assert_array_equal(tr.data["active_fluid"], [[0,0],[1,0],[1,0],[1,0],[0,0]])
    np.testing.assert_array_equal(tr.data["born_fluid"], tr.data["active_fluid"])
    np.testing.assert_allclose(tr.data["v"][1:4,0], [[0,1,0]]*3, atol=1e-9)
    np.testing.assert_allclose(tr.frame(-1).v[:2], 0., atol=1e-12)
    raw = run/"native_raw/jet"
    assert np.array_equal(np.fromfile(raw/"accepted_active.u8", "u1").reshape(-1,2), tr.data["active_fluid"][1:])
    # A plausible native mass file must agree independently with the event ledger.
    file = raw/"fluid_mass.json"
    budget = read_json(file)
    save_json(file, dict(budget, spawned_kg=budget["spawned_kg"]*.5))
    assert not native.run_audit(b, run/"native_raw", run)["passed"]
    save_json(file, budget)
    with (raw/"accepted_active.u8").open("r+b") as masks:
        masks.write(b"\x00")
    assert not native.run_audit(b, run/"native_raw", run)["passed"]


def test_dynamic_health_rejects_legacy_binary(tmp_path, monkeypatch):
    p = Paths()
    dt = description(p, "g2_water_bell")["stages"][0]["dt_s"]
    b = build(p, "g2_water_bell", None, "base", tmp_path/"bundle", dt)
    native = adapters(p)["sphipc_cpu"]
    def legacy_health(job, name, *args):
        assert name == "contact_health"
        (job/"contact_health.log").write_text("free_force_l2_N,energy_J\n0,0\n")
    monkeypatch.setattr(native, "command", legacy_health)
    with pytest.raises(ValueError, match="lacks Phase 0"):
        native.prepare_input(b, tmp_path/"native")


def test_per_face_wall_and_region_materials(tmp_path):
    p = Paths()
    s = description(p, "smoke_drop")
    s["physics"]["equilibrium_angles"].append(130.)
    s["solids"][0]["material_regions"] = [dict(bounds=[[0,-1,-1],[1,1,1]], young_Pa=180000., density_kg_m3=1300.)]
    s["solids"].append(dict(name="wall", kind="wall", shape="plane", lo=[-.01,-.004,-.01],
                            hi=[.01,-.004,.01], coating_id=[0,1]))
    b = write_bundle(tmp_path/"case", *construct(p,s,"wet","base"))
    m = validate(b)
    a = load_arrays(b,m)
    wall = m["groups"][-1]["start"]
    assert a["fixed"][wall:].all() and a["tets"].max() < wall
    np.testing.assert_array_equal(a["surface_material"][-2:], [0,1])
    assert set(a["tet_density"]) == {1000.,1300.}
    assert set(a["tet_young"]) == {90000.,180000.}
    centers = a["x_ref"][a["tets"]].mean(axis=1)
    np.testing.assert_array_equal(a["tet_density"], np.where(centers[:, 0] >= 0, 1300., 1000.))


def test_group_catalog_and_resolution_dependent_slot_ranges(tmp_path):
    p = Paths()
    ids = {k for k in catalog(p) if k.startswith(("g1_", "g2_"))}
    assert len(ids) == 10 and "g1_oscillating_drop" in ids
    pools = []
    for level in ("base","standard","fine"):
        dt = description(p, "g2_colliding_jets", level)["stages"][0]["dt_s"]
        b = build(p, "g2_colliding_jets", None, level, tmp_path/level, dt)
        m = validate(b)
        a, b = m["emitters"]
        assert a["slot_first"]+a["slot_count"] == b["slot_first"]
        assert m["counts"]["initial_active_liquid"] == 0 and m["stages"][0]["duration_s"] == dt
        assert m["full_duration_s"] == .02688 and a["t_end"] == .02688
        pools.append(m["counts"]["liquid_slots"])
    assert 0 < pools[0] < pools[1] < pools[2] < 80000


def test_control_allowances_do_not_leak_between_arms(tmp_path):
    p = Paths()
    name = "g1_cube_to_sphere"
    arms = ["standard", "high_gamma", "high_viscosity"]
    bundles = [build(p,name,a,"base",tmp_path/a) for a in arms]
    m = read_json(bundles[1]/"case.json")
    m["physics"]["nu"] *= 2
    save_json(bundles[1]/"case.json",m)
    with pytest.raises(ValueError,match="physics.nu"):
        verify_controls(bundles, arms[0], {"high_gamma":["physics.surface_tension"],"high_viscosity":["physics.nu"]})


def test_coating_break_bracket_and_exclusive_slot_inventory(tmp_path):
    p = Paths()
    m,a = construct(p, description(p,"g1_coating_swap"), "soft_wettable_lower","base")
    x = a["x_initial"]
    apart = x.copy()
    upper = next(g for g in m["groups"] if g["name"] == "upper")
    apart[upper["start"]:,1] += .006
    tr = Trajectory(write_trajectory(tmp_path/"trajectory",m,a,3,[Frame(0,x),Frame(.01,x),Frame(.02,apart)]))
    probe, = load_probes(m,tr,tmp_path)
    rows = [probe.sample(i,tr.frame(i)) for i in range(3)]
    owners = np.load(tmp_path/"coating_owner.npy", allow_pickle=False)
    assert owners.shape == (3,tr.nf)
    np.testing.assert_array_equal(owners[0],3)
    np.testing.assert_array_equal(owners[-1],1)
    assert [r["bridge_connected"] for r in rows] == [1,1,0]
    assert rows[0]["bridge_neck_radius_m"] > 0 and rows[-1]["bridge_neck_radius_m"] is None
    assert rows[-1]["separated_residue_on_both_plates"] == 0 and probe.summary["first_two_sided_separation_s"] is None
    assert probe.summary["break_last_connected_s"] == .01 and probe.summary["break_first_separated_s"] == .02
    mass = a["mass"][:tr.nf].sum()
    for row in rows:
        assert sum(v for k,v in row.items() if k.endswith("_kg")) == pytest.approx(mass)
    with (tmp_path/"coating_inventory.csv").open() as f:
        owners = list(csv.DictReader(f))
    assert [int(r["slot"]) for r in owners] == list(range(tr.nf))
    assert {r["owner"] for r in owners} == {"lower"}


def test_coating_comparison_requires_two_observed_separations():
    common = dict(solver="cpu", resolution="base", final_time_s=.8, break_first_separated_s=.4)
    lower = dict(common, arm="soft_wettable_lower", final_upper_transfer_fraction=.2, final_upper_minus_lower_fraction=-.5)
    upper = dict(common, arm="soft_wettable_upper", final_upper_transfer_fraction=.7, final_upper_minus_lower_fraction=.6)
    case = {"probes":{"coating_swap":{}}}
    comparison_columns(case, [lower, upper])
    assert lower["swap_dominant_side_reversed"] and upper["swap_upper_fraction_difference"] == pytest.approx(.5)
    upper["break_first_separated_s"] = None
    comparison_columns(case,[lower,upper])
    assert lower["swap_dominant_side_reversed"] is None and upper["swap_upper_fraction_difference"] is None


def test_installed_probe_reduces_accepted_frames(tmp_path, monkeypatch):
    p = Paths()
    b = build(p,"g1_cube_to_sphere",None,"base",tmp_path/"case_bundle",.00025)
    case = read_json(b/"case.json")
    case["probes"] = {"example": {"scale": 2.}}
    save_json(b/"case.json",case)
    a = load_arrays(b,case)
    x = a["x_initial"]
    write_trajectory(tmp_path/"standard_trajectory",case,a,2,[Frame(0.,x),Frame(.00025,x+.001)])
    save_json(tmp_path/"capabilities.json", {"fluid":True})
    save_json(tmp_path/"cost.json", {})
    save_json(tmp_path/"run_meta.json", {"solver":"external"})
    save_json(tmp_path/"audit.json", {"method":"example", "passed":True})

    def statistic(probe, frame, options):
        points, _ = probe.fluid(frame)
        value = float(points[:,1].max())*options["scale"]
        probe.peak("highest_scaled_y", value)
        return {"scaled_y": value}

    class Entry:
        def load(self):
            return statistic

    def discover(group,name):
        assert (group,name) == ("sphbench.probes","example")
        return [Entry()]

    monkeypatch.setattr("sphbench.probes.entry_points", discover)
    summary = measure(tmp_path)
    with (tmp_path/"metrics.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 2 and summary["highest_scaled_y"] == float(rows[-1]["scaled_y"])
    assert summary["final_scaled_y"] == pytest.approx((x[:,1].max()+.001)*2)


def test_display_breaks_recycled_slot_chord_with_unchanged_mask(tmp_path):
    p = Paths()
    m,a = construct(p, description(p,"g2_water_bell"), "standard_bell","base")
    nf = m["counts"]["liquid_slots"]
    x = a["x_initial"]
    alive = np.zeros(nf, bool)
    alive[0] = True
    born = np.zeros(nf, bool)
    velocity, density = np.ones_like(x), np.full(nf,1000.)
    frame0 = Frame(0., x, velocity*0, density, active_fluid=born, born_fluid=born)
    frame1 = Frame(.01, x+.001, velocity, density, active_fluid=alive, born_fluid=alive)
    frame2 = Frame(.02, x+.005, velocity*3, density*1.1, active_fluid=alive, born_fluid=alive)
    tr = Trajectory(write_trajectory(tmp_path/"tr",m,a,3,[frame0,frame1,frame2],("active_fluid","born_fluid","v","rho")))
    display = tr.at_time(.015)
    np.testing.assert_array_equal(display.x[0], frame1.x[0])
    np.testing.assert_array_equal(display.v[0], frame1.v[0])
    assert display.rho[0] == frame1.rho[0]
    np.testing.assert_allclose(display.v[-1],2.)
