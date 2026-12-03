from sphbench.catalog_defaults import wall
from sphbench.jeske_cases import paper_scene


def build_case(resolution):
    length = .04
    radius = .45456400513648987 * length
    arms = {"wet": {}, "weak": {"physics.equilibrium_angles.1": 130.,
                                "external_baselines.splishsplash.jeske23.surfaceTensionBoundary": 0.,
                                "external_baselines.splishsplash.akinci13.surfaceTensionBoundary": 0.}}
    probes = {"sphere": {"body": "sphere", "center_m": [0, 0, 0], "radius_m": radius},
              "sphere_tail": {"radius_m": radius}}
    s = paper_scene(__file__, "CoveredSphere", resolution, length, [7, 15, 19], [.004, .0015, .001],
                    .60, [[-.036, -.085, -.036], [.036, .047, .036]], [0, 1.9080313444137573, 0],
                    arms, probes, ["slice_xy", "iso"])
    s["solids"].insert(0, wall("sphere", "sphere", center=[0, 0, 0], radius=radius,
                               subdivisions=2 if resolution == "base" else 3, coating_id=1))
    s["visualization"]["overlay"] = [dict(field="central_tail_band_fraction", label="Tail", scale=100, unit="%")]
    s["physics"]["equilibrium_angles"] = [90., 30.]
    return s
