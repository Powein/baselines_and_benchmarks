"""Independent CUDA mechanism and scaling windows of the registered V2 press."""
import argparse
from pathlib import Path
import tempfile

import numpy as np
import trimesh

from sphbench.adapters.native import Native, _stage_input
from sphbench.assets.fluid_sampler import signed_distance
from sphbench.cases import construct, description
from sphbench.io import Paths, csv_rows, read_json, sha256
from sphbench.ir import load_arrays, write_bundle
from sphbench.runner import execute


def dry_state(dry_run, press_state, final_stage):
    dry = read_json(dry_run/"case_bundle/case.json")
    native = (dry_run/"native_raw").resolve()
    if press_state is None:
        job = native/final_stage
        endpoint = job/"final_state"/f"state_{sum(1 for _ in csv_rows(job/'steps.csv'))}"
    else:
        endpoint = press_state.resolve()
        job = endpoint.parents[1]
        if job.parent != native or endpoint.parent.name not in ("checkpoints", "final_state"):
            raise ValueError("Choose a native checkpoint from the specified dry press run")
    stage = next(s for s in dry["stages"] if s["name"] == job.name)
    state = read_json(endpoint/"state.json")
    if press_state is None and abs(state["time_s"]-stage["duration_s"]) > 1e-12:
        raise ValueError(f"The source checkpoint must end the dry {final_stage} stage")
    row = next(r for r in csv_rows(job/"outer_frames.csv") if int(r["segment"]) == state["step"])
    if abs(float(row["time_s"])-state["time_s"]) > 1e-12:
        raise ValueError("The checkpoint and recorded outer time differ")
    dry_time = sum(s["duration_s"] for s in dry["stages"][:dry["stages"].index(stage)])+state["time_s"]
    n = dry["counts"]["nodes"]
    x, v = (np.fromfile(endpoint/(key+".bin"), "<f8").reshape(n, 3) for key in ("x", "v"))
    recorded = np.fromfile(job/"accepted_x.f64", "<f8", count=n*3, offset=(state["step"]-1)*n*24)
    np.testing.assert_array_equal(x, recorded.reshape(n, 3))
    return dry, stage, endpoint, dry_time, x, v


def contact_load(paths, dry_run, dry, stage, endpoint):
    with tempfile.TemporaryDirectory() as td:
        control = Path(td)/"dry_load"
        _stage_input(dry_run/"case_bundle", control, dry, stage, endpoint)
        Native(paths, "cuda").command(control, "health", ["--contact-health", control/"input", control])
        health, = csv_rows(control/"health.log")
    return float(health["free_force_l2_N"])


def packed_hold(paths, case, a, dry_run, drop_counts, press_state=None, load_gap_dx=.70):
    """Place the synthetic liquid load on a recorded, fully accepted dry configuration."""
    dry, stage, endpoint, dry_time, x_solid, v_solid = dry_state(dry_run, press_state, "hold")
    rest = load_arrays(dry_run/"case_bundle", dry)
    nf = case["counts"]["liquid_slots"]
    np.testing.assert_array_equal(a["tets"]-nf, rest["tets"])
    for g in dry["groups"]:
        nodes = np.arange(g["start"], g["start"]+g["count"])
        delta = a["x_ref"][nf+nodes]-rest["x_ref"][nodes]
        # The local dry platen may start closer to the foam by a rigid translation.
        np.testing.assert_allclose(delta-(delta[0] if g["name"] == "platen" else 0.), 0., atol=1e-15)
    a["x_initial"][nf:], a["v_initial"][nf:] = x_solid, v_solid
    dx = case["physics"]["diameter"]
    bodies = {}
    for g in case["groups"]:
        if g["kind"] != "fluid":
            tri = a["surface"][a["body_id"][a["surface"][:, 0]] == g["id"]]
            idx, local = np.unique(tri, return_inverse=True)
            bodies[g["name"]] = trimesh.Trimesh(a["x_initial"][idx], local.reshape(-1, 3), process=False)

    def liquid_zone(radius, lo_y, hi_y, avoid, gap_dx=.70):
        axis = np.arange(-radius+.31*dx, radius, dx)
        xyz = np.stack(np.meshgrid(axis, np.arange(lo_y, hi_y, dx), axis+.13*dx, indexing="ij"), axis=-1).reshape(-1, 3)
        xyz = xyz[np.hypot(xyz[:, 0], xyz[:, 2]) <= radius]
        for name in avoid:
            mesh = bodies[name]
            clearance = gap_dx*dx
            inside = ((xyz >= mesh.bounds[0]-clearance) & (xyz <= mesh.bounds[1]+clearance)).all(axis=1)
            keep = np.ones(len(xyz), bool)
            keep[inside] = signed_distance(mesh, xyz[inside], mesh_units=True) < -clearance
            xyz = xyz[keep]
        return xyz

    # Flood the available pore space and the underside of the screen, then put
    # the rest of the inventory into the well and separated midair drops.
    plate_bottom = bodies["platen"].bounds[0, 1]
    wet = liquid_zone(.028, .0550, plate_bottom-load_gap_dx*dx, ["sponge", "wire_screen", "platen"], load_gap_dx)
    pool = liquid_zone(.0251, .72*dx, .0051, ["duck_large", "duck_small"])
    # Preserve a filled central pore region and a level pool surface when the
    # wider intermediate state has more available sites than the water inventory.
    if len(wet)+len(pool) > .95*nf:
        radius_order = np.argsort(np.hypot(wet[:,0], wet[:,2]), kind="stable")
        wet = wet[radius_order[:int(.65*nf)]]
        y_order = np.argsort(pool[:,1], kind="stable")
        pool = pool[y_order[:int(.95*nf)-len(wet)]]
    perm = np.random.default_rng(37)
    drops = []
    for g in case["groups"]:
        if g["kind"] == "fluid":
            original = a["x_initial"][g["start"]:g["start"]+g["count"]]
            drops += list(np.split(original.copy(), drop_counts[g["name"]]))
    falling = np.concatenate([drops[i] for i in perm.permutation(len(drops))])[:nf-len(pool)-len(wet)]
    falling[:, 1] -= .048
    x = np.vstack((wet, pool, falling))
    # Mix the three per-drop particle masses throughout each zone, retaining
    # spatial order within each contiguous fluid group as in the original rain.
    spatial_order = np.argsort(perm.permutation(a["body_id"][:nf]), kind="stable")
    a["x_initial"][:nf] = a["x_ref"][:nf] = x[spatial_order]
    a["v_initial"][:nf] = 0.
    a["v_initial"][np.flatnonzero(spatial_order >= len(wet)+len(pool)), 1] = -.55
    # The loaded skeleton already carries a measurable elastic/contact load.
    # Measure its dry contact force with the same activation scale before adding water.
    dry["physics"].update(diameter=dx, dhat=case["physics"]["dhat"])
    force = contact_load(paths, dry_run, dry, stage, endpoint)
    case["preflight"]["max_rest_force_N"] = force*(1.+1e-7)+1e-7
    origin = dry.get("pilot_initialization", {}).get("dry_time_s", 0.)
    case["pilot_initialization"] = dict(source=str(dry_run), dry_checkpoint=str(endpoint),
                    source_time_s=dry_time, dry_time_s=origin+dry_time,
                    checkpoint_x_sha256=sha256(endpoint/"x.bin"), checkpoint_v_sha256=sha256(endpoint/"v.bin"),
                    dry_contact_force_N=force, compressed_gap_dx=load_gap_dx,
                    compressed_zone_particles=len(wet), pool_particles=len(pool),
                    midair_particles=len(falling), purpose="independent wet-load timing; artificial liquid placement")


def pilot(paths, kind, arm, dx_mm=None, step_ms=None, steps=None, dry_run=None, press_state=None, load_gap_dx=.70):
    if kind == "rebound":
        if dry_run is None or any(v is not None for v in (dx_mm, step_ms, steps, press_state)):
            raise ValueError("The dry rebound uses --press-run and its complete squeeze endpoint")
        dry_run = dry_run.resolve()
        case, stage, endpoint, dry_time, x, v = dry_state(dry_run, None, "squeeze")
        if case["counts"]["liquid_slots"] or case["arm_id"] != arm:
            raise ValueError("The dry continuation needs the original dry arm")
        a = load_arrays(dry_run/"case_bundle", case, mmap=False)
        a["x_initial"], a["v_initial"] = x, v
        force = contact_load(paths, dry_run, case, stage, endpoint)
        case["preflight"]["max_rest_force_N"] = force*(1.+1e-7)+1e-7
        original = {s["name"]: s for s in case["stages"]}
        case["stages"] = [dict(original[source], name=name, duration_s=ms*.001, dt_s=step*.001)
            for source,name,ms,step in (("hold","hold_entry",1,.03125),("hold","hold",3,.0625),
                ("retract","retract_entry",4,.0625),("retract","retract_release",10,.125),
                ("retract","retract",26,.5),("settle","settle",12,1.))]
        case["case_id"] = "g4_v2_pilot_rebound"
        case["visualization"]["keyframe_times_s"] = [0., .004, .018, .044, .056]
        case["pilot_initialization"] = dict(source=str(dry_run), dry_checkpoint=str(endpoint), dry_time_s=dry_time,
                        checkpoint_x_sha256=sha256(endpoint/"x.bin"), checkpoint_v_sha256=sha256(endpoint/"v.bin"),
                        dry_contact_force_N=force, purpose="continuous dry hold, lift and rebound from peak stroke")
        return case, a
    spec = description(paths, "g4_sponge_squeeze_v2")
    res = spec["resolutions"]["base"]
    if dx_mm is not None:
        res.update(diameter=dx_mm*.001, dhat=.3*dx_mm*.001)
    dx = res["diameter"]
    spec["preflight"]["min_fluid_clearance_m"] = .28*dx
    if kind == "press":
        spec["fluid"] = []
        # Start the dry pilot at the full arm's end-of-approach platen height.
        plate = next(s for s in spec["solids"] if s["name"] == "platen")
        approach = next(st for st in spec["stages"] if st["name"] == "approach")
        shift = approach["prescribed_supports"][0]["velocity"][1]*approach["duration_s"]
        plate["lo"][1] += shift
        plate["hi"][1] += shift
        plate["fixed_above_y_m"] += shift
        stages = {st["name"]: st for st in spec["stages"]}
        spec["stages"] = [
            dict(stages[source], name=name, duration_s=duration*.001, dt_s=dt*.001)
            for source, name, duration, dt in (("rain","rain",4,1), ("squeeze","entry",12,.5),
                 ("squeeze","squeeze",14,.25), ("hold","hold",4,.25), ("retract","retract",40,.5),
                 ("settle","settle",12,1))]
    elif kind == "ducks":
        spec["solids"] = [s for s in spec["solids"] if s["name"] in
                          ("duck_large", "duck_small", "chamber", "glass_front")]
        spec["probes"] = {"wet_ducks": spec["probes"]["wet_ducks"]}
        # Only the float pilot starts with a pool. Full arms start from a dry recess.
        spec["fluid"] = [dict(name="bath", shape="bath", bounds=[[-.026, .0004, -.026], [.026, .0052, .026]],
                              avoid=["duck_large", "duck_small"], clearance_m=.85*dx, radius_m=.0252,
                              mesh_units=True),
                         dict(name="shower", shape="spheres", radius=.0023, velocity_m_s=[0., -.48, 0.],
                              centers=[[-.005, .0178, -.0048], [-.014, .0131, -.003],
                                       [.0065, .0154, .0046], [.0135, .0114, .0071]])]
        spec["stages"] = [dict(name="shower", duration_s=.050, dt_s=.0005)]
    elif kind == "impact":
        # The registered initial rain inventory and untouched dry scene.
        spec["stages"] = spec["stages"][:1]
        spec["stages"][0].update(duration_s=.002, dt_s=.0005)
    else:
        if dry_run is None:
            raise ValueError("The loaded window requires --press-run from a dry V2 compression")
        spec["stages"] = [next(s for s in spec["stages"] if s["name"] == "hold")]
        spec["stages"][0]["duration_s"] = .00075
    if step_ms is not None:
        for st in spec["stages"]:
            st["dt_s"] = .001*step_ms
    if steps is not None:
        if len(spec["stages"]) != 1:
            raise ValueError("A step-count window needs one stage")
        spec["stages"][0]["duration_s"] = steps*spec["stages"][0]["dt_s"]
    spec["case_id"] = "g4_v2_pilot_"+kind
    end = sum(st["duration_s"] for st in spec["stages"])
    spec["visualization"]["keyframe_times_s"] = [end*i/5 for i in range(6)]
    meta, arrays = construct(paths, spec, arm, "base")
    if kind == "loaded":
        if load_gap_dx <= spec["preflight"]["min_fluid_clearance_m"]/dx:
            raise ValueError("The synthetic water spacing must clear the case preflight gate")
        packed_hold(paths, meta, arrays, dry_run.resolve(), {g["name"]: len(g["centers"]) for g in spec["fluid"]},
                    press_state, load_gap_dx)
    return meta, arrays


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("kind", choices=("press", "rebound", "ducks", "impact", "loaded"))
    cli.add_argument("--arm", default="with_surface_tension", choices=("with_surface_tension", "no_surface_tension"))
    cli.add_argument("--dx-mm", type=float)
    cli.add_argument("--step-ms", type=float)
    cli.add_argument("--steps", type=int)
    cli.add_argument("--timeout-s", type=float)
    cli.add_argument("--runs-root", type=Path)
    cli.add_argument("--press-run", type=Path)
    cli.add_argument("--press-state", type=Path, help="use a specific closed dry outer frame for the loaded window")
    cli.add_argument("--load-gap-dx", type=float, default=.70, help="initial compressed-zone SDF clearance in particle diameters")
    cli.add_argument("--bundle-out", type=Path, help="prepare this independent window for a subsequent run")
    args = cli.parse_args()
    paths = Paths()
    with tempfile.TemporaryDirectory() as temp:
        meta, arrays = pilot(paths, args.kind, args.arm, args.dx_mm, args.step_ms, args.steps,
                             args.press_run, args.press_state, args.load_gap_dx)
        bundle = write_bundle(args.bundle_out or Path(temp)/"bundle", meta, arrays)
        print(meta["case_id"], meta["counts"], flush=True)
        if not args.bundle_out:
            print(execute(paths, bundle, "sphipc_cuda", args.runs_root or paths.runs/"g4_v2_pilots",
                          preview=False, timeout_s=args.timeout_s), flush=True)
