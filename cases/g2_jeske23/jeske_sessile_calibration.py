from pathlib import Path
import runpy


def build_case(resolution):
    original = Path(__file__).parents[1]/"g1_adhesion_cohesion"/"g1_sessile_drop.py"
    spec = runpy.run_path(str(original))["build_case"](resolution)
    dx = spec["resolutions"][resolution]["diameter"]
    # A closed backing gives the volume map a defined interior. Release from rest above it.
    spec["solids"][0].update(shape="box", lo=[-.009, -.002, -.009])
    spec["fluid"][0]["center"][1] = 1.0*dx
    spec["probes"]["sessile"]["contact_height_dx"] = 1.6
    field = "external_baselines.splishsplash.jeske23.surfaceTensionBoundary"
    spec.update(case_id=Path(__file__).stem, baseline_arm="ratio_0",
                arms={"ratio_0": {}, "ratio_6": {field: 750.}, "ratio_12": {field: 1500.}})
    spec["external_baselines"] = {"splishsplash": dict(length_m=.04, time_s=.2, kernel=0,
                                  max_native_dt=.0002, jeske23=dict(surfaceTension=125., surfaceTensionBoundary=0.,
                                  surfaceTensionViscosity=.2, surfaceTensionViscosityBoundary=0.,
                                  surfaceTensionMaxIter=100, surfaceTensionMaxError=.001))}
    return spec
