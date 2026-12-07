"""Drive the unchanged Phase 2R-1 native CPU adapter with a private force law."""
import argparse
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import ConvexHull

from sphbench.adapters.native import Native, _stage_input
from sphbench.io import Paths, fingerprint, read_json, save_json, sha256
from sphbench.ir import load_arrays, validate, write_bundle
from sphbench.metrics import measure
from sphbench.trajectory import Trajectory

from calibrate import LAWS, ROOT, OUT
from drop import stress

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from probe_surface_window import window


def source_arm(case_id, arm):
    manifest = ROOT/"docs/archive/phase2r1_results"/case_id/"comparison_manifest.json"
    row, = (r for r in read_json(manifest)["runs"] if r["arm"]==arm and r["solver"]=="sphipc_cuda")
    source = (manifest.parent/row["path"]).resolve()
    if fingerprint(read_json(source/"case_bundle/case.json")) != row["case_sha256"]:
        raise ValueError(f"Source does not match its archived fingerprint: {source}")
    return source


def drop_result(run, law, tail=True):
    tr = Trajectory(run/"standard_trajectory")
    phy = read_json(run/"case_bundle/case.json")["physics"]
    mass = tr.data["mass"][:tr.nf]
    def fields(k):
        f = tr.frame(k)
        return stress(f.x[:tr.nf],mass,f.rho[:tr.nf],phy,law)
    end = fields(-1)
    req = (3*mass.sum()/(4*np.pi*phy["rho0"]))**(1/3)
    hull = ConvexHull(tr.frame(-1).x[:tr.nf])
    cost, audit = read_json(run/"cost.json"), read_json(run/"audit.json")
    end.update(sphericity=(36*np.pi*hull.volume**2)**(1/3)/hull.area,
               laplace_Pa=2*phy["surface_tension"]/req,time_ms=1000*tr.t[-1],
               accepted=cost["accepted_segments"], rejected=cost["bisection_rejections"],
               max_relative_residual=cost["max_true_linear_residual"],
               max_mass_error_kg=audit["mass_balance_error_kg"])
    for key in ("fluid_solid_hits","solid_solid_hits","tet_segment_failures","max_particle_change_kg"):
        end[key] = max(s[key] for s in audit["stages"])
    if tail:
        outer = np.flatnonzero(tr.data["outer"] & (tr.t >= tr.t[-1]-.009-1e-12))
        values = [fields(k)["pressure_Pa"] for k in outer]
        end.update(tail_mean_Pa=float(np.mean(values)),tail_sd_Pa=float(np.std(values)))
    return end


def replay(name, case_id, arm, begin, end):
    law = read_json(OUT/f"{name}_calibration.json")
    source = source_arm(case_id,arm)
    out = OUT/f"{name}_{arm}_{begin:g}_{end:g}"
    out.mkdir(exist_ok=False)
    case = validate(source/"case_bundle")
    arrays = load_arrays(source/"case_bundle",case,mmap=False)
    checkpoint = window(source,case,begin/1000,end/1000,arrays)
    case["physics"].update(surface_support_ratio=law["support"],surface_area_scale=law["cA"])
    bundle, work = out/"case_bundle", out/"native_raw"
    write_bundle(bundle,case,arrays)
    native = Native(Paths(),"cpu")
    native.exe = (OUT/"build"/name/"probe.exe").resolve(strict=True)
    save_json(out/"run_meta.json",dict(name=name,source=source.name,source_case_sha=sha256(source/"case_bundle/case.json"),
              law=law,checkpoint=checkpoint.as_posix(),begin_ms=begin,end_ms=end,executable=native.check_available()))
    save_json(out/"capabilities.json",native.capabilities())
    first = case["stages"][0]
    _stage_input(bundle,work/first["name"],case,first)
    native.run(bundle,work,out)
    audit = native.run_audit(bundle,work,out)
    save_json(out/"audit.json",audit)
    if not audit["passed"] or not audit["mass_budget_passed"]:
        raise RuntimeError(f"Native audit failed at {out}")
    native.export_standard_trajectory(bundle,work,out)
    if "cube" in case["probes"]:
        result = drop_result(out,law)
        save_json(out/"drop_result.json",result)
        print(name,arm,result,flush=True)
    else:
        measure(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate",choices=LAWS)
    parser.add_argument("case_id")
    parser.add_argument("arm")
    parser.add_argument("begin_ms",type=float)
    parser.add_argument("end_ms",type=float)
    args = parser.parse_args()
    replay(args.candidate,args.case_id,args.arm,args.begin_ms,args.end_ms)
