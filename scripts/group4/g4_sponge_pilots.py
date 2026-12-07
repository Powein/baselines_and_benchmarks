"""Run isolated CUDA checks with the same mesh, materials and wetting law as the full press."""
import argparse
from pathlib import Path
import tempfile

from sphbench.cases import construct, description
from sphbench.catalog_defaults import wall
from sphbench.io import Paths
from sphbench.ir import write_bundle
from sphbench.runner import execute


def pilot(paths, mechanism, arm, resolution, *, ballasted=False):
    s = description(paths, "g4_sponge_squeeze", resolution)
    solids = {body["name"]: body for body in s["solids"]}
    dt = s["stages"][0]["dt_s"]
    if mechanism == "float":
        s["solids"] = [solids["duck"], wall("tray", "tank", lo=[-.0052, 0, -.0041], hi=[.0052, .006, .0041])]
        if ballasted:
            duck = solids["duck"]
            duck["density_kg_m3"] = 140.
            duck["material_regions"] = [dict(bounds=[[-.005, 0, -.004], [.005, .00110, .004]], density_kg_m3=1040.)]
        s["fluid"] = [dict(name="bath", shape="bath", bounds=[[-.0052, 0, -.0041], [.0052, .0036, .0041]],
                           avoid=["duck"], clearance_m=.8*s["resolutions"][resolution]["diameter"], mesh_units=True)]
        s["probes"].pop("sponge_squeeze")
        s["stages"] = [dict(name="float", dt_s=dt, duration_s=.100)]
        s["visualization"].update(bounds_m=[[-.006, -.001, -.005], [.006, .009, .005]],
                                  keyframe_times_s=[0., .010, .025, .050, .075, .100])
    else:
        s["solids"] = [b for b in s["solids"] if b["name"] != "duck"]
        s["probes"].pop("duck_motion")
        if mechanism == "press":
            hold = next(i for i, stage in enumerate(s["stages"]) if stage["name"] == "hold")
            s["stages"] = s["stages"][:hold+1]
            s["fluid"] = []
            s["stages"][0]["duration_s"] = .010
            s["stages"][-1]["duration_s"] = .010
        else:
            s["stages"] = s["stages"][:1]
            s["fluid"][0]["centers"] = s["fluid"][0]["centers"][:7]
        end = sum(stage["duration_s"] for stage in s["stages"])
        s["visualization"]["keyframe_times_s"] = [end*i/5 for i in range(6)]
    s["case_id"] = "g4_pilot_" + mechanism + ("_ballasted" if ballasted else "")
    s["visualization"]["overlay"] = []
    return construct(paths, s, arm, resolution)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mechanism", choices=["float", "press", "rain"])
    cli.add_argument("--arm", choices=["with_surface_tension", "no_surface_tension"], default="with_surface_tension")
    cli.add_argument("--resolution", default="base", choices=["base", "standard", "fine"])
    cli.add_argument("--runs-root", type=Path)
    cli.add_argument("--ballasted", action="store_true", help="test a heavier belly on the free float")
    args = cli.parse_args()
    if args.ballasted and args.mechanism != "float":
        cli.error("--ballasted applies to the float test")
    paths = Paths()
    root = args.runs_root or paths.runs / "g4_pilots"
    with tempfile.TemporaryDirectory() as temp:
        meta, arrays = pilot(paths, args.mechanism, args.arm, args.resolution, ballasted=args.ballasted)
        bundle = write_bundle(Path(temp)/"bundle", meta, arrays)
        print(execute(paths, bundle, "sphipc_cuda", root, preview=False), flush=True)
