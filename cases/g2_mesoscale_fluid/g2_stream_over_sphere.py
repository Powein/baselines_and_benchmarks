from sphbench.catalog_defaults import drain, nozzle, scene, wall


def build_case(resolution):
    s = scene("g2_stream_over_sphere", "Vertical circular jet incident on a coated fixed sphere", resolution,
              [.00040,.00028,.00020], [.00040,.00028,.00020], .0336, [[-.014,-.018,-.014],[.014,.014,.014]],
              {"hydrophilic_30": {}, "neutral_90": {"physics.equilibrium_angles.1": 90.},
               "hydrophobic_130": {"physics.equilibrium_angles.1": 130.}, "no_surface_tension": {"physics.surface_tension": 0.}},
              {"sphere": {"body": "sphere", "center_m": [0,0,0], "radius_m": .005},
               "nozzle_backflow": {"walls": ["nozzle"]}})
    s["physics"]["equilibrium_angles"] = [90., 30.]
    dx = s["resolutions"][resolution]["diameter"]
    s["solids"] = [wall("sphere", "sphere", center=[0,0,0], radius=.005, coating_id=1, subdivisions=3)]
    nozzle(s, "nozzle", dx, [0,.010,0], [0,-1,0], 1., .0022)
    drain(s, *s["visualization"]["bounds_m"])
    s["visualization"].update(views=["xy","iso"], comparison_views=["xy","iso"], overlay=[
        dict(field="equator_wet_fraction", label="Equator wet", scale=100, unit="%"),
        dict(field="separation_angle_deg", label="Wet extent", unit="deg")])
    return s
