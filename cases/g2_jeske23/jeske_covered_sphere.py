from sphbench.catalog_defaults import wall
from sphbench.jeske_cases import extended_window, paper_scene


def build_case(resolution):
    length = .04
    radius = .45456400513648987 * length
    arms = {"wet": {}, "weak": {"physics.equilibrium_angles.1": 130.,
                                "external_baselines.splishsplash.jeske23.surfaceTensionBoundary": 0.,
                                "external_baselines.splishsplash.akinci13.surfaceTensionBoundary": 0.}}
    model = "external_baselines.splishsplash.jeske23."
    for boundary in (1500, 750):
        for viscosity in (.20, .05, .01, .001, 0.):
            # Keep the original FP32 reference coefficients where applicable.
            arm = f"b{boundary}_v{round(viscosity*1000):03d}"
            arms[arm] = {}
            if boundary == 750:
                arms[arm][model + "surfaceTensionBoundary"] = 750.
            if viscosity != .20:
                arms[arm][model + "surfaceTensionViscosity"] = viscosity
    for arm, nu, friction in (("wet_nu080", 8e-5, 0.), ("wet_nu200", 2e-4, 0.),
                              ("wet_nu500_f20", 5e-4, .2)):
        arms[arm] = {"physics.equilibrium_angles.1": 10., "physics.nu": nu, "physics.friction": friction}
    probes = {"sphere": {"body": "sphere", "center_m": [0, 0, 0], "radius_m": radius},
              "sphere_tail": {"radius_m": radius}}
    s = paper_scene(__file__, "CoveredSphere", resolution, length, [7, 15, 19], [.002, .0015, .001],
                    .60, [[-.036, -.085, -.036], [.036, .047, .036]], [0, 1.9080313444137573, 0],
                    arms, probes, ["slice_xy", "iso"])
    s["solids"].insert(0, wall("sphere", "sphere", center=[0, 0, 0], radius=radius,
                               subdivisions=2 if resolution == "base" else 3, coating_id=1))
    s["visualization"]["overlay"] = [dict(field="central_tail_band_fraction", label="Tail", scale=100, unit="%")]
    s["physics"]["equilibrium_angles"] = [90., 30.]
    long = extended_window(s, .9)
    arms["long_high"] = {**long, **arms["wet_nu080"]}
    arms["long_low"] = {**long, **arms["b750_v000"]}
    arms["long_zero_strong"] = {**long, **arms["b1500_v000"]}
    for viscosity in (.005, .01):
        arms[f"long_v{round(viscosity*1000):03d}"] = {
            **long, model + "surfaceTensionBoundary": 750., model + "surfaceTensionViscosity": viscosity}
    return s
