from sphbench.catalog_defaults import drain, nozzle, scene, wall


def build_case(resolution):
    s = scene("g2_stream_over_sphere", "Vertical circular jet incident on a coated fixed sphere", resolution,
              [.00075,.00036,.00022], .000125, .030, [[-.010,-.009,-.010],[.010,.011,.010]],
              {"hydrophilic_30": {}, "neutral_90": {"physics.equilibrium_angles.1": 90.},
               "hydrophobic_130": {"physics.equilibrium_angles.1": 130.}, "no_surface_tension": {"physics.surface_tension": 0.}},
              {"sphere": {"body": "sphere", "center_m": [0,0,0], "radius_m": .006}})
    s["physics"]["equilibrium_angles"] = [90., 30.]
    dx = s["resolutions"][resolution]["diameter"]
    s["solids"] = [wall("sphere", "sphere", center=[0,0,0], radius=.006, coating_id=1,
                        subdivisions=2 if resolution == "base" else 3)]
    nozzle(s, "nozzle", dx, [0,.0075,0], [0,-1,0], 1.2, .0018)
    drain(s, [-.010,-.008,-.010], [.010,.011,.010])
    return s
