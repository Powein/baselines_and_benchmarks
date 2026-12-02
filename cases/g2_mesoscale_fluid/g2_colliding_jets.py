from sphbench.catalog_defaults import drain, nozzle, scene


def build_case(resolution):
    s = scene("g2_colliding_jets", "Two oblique round jets intersect above an open drain", resolution,
              [.00060,.00032,.00020], .0001, .016, [[-.007,-.011,-.009],[.007,.006,.009]],
              {"standard_water": {}, "high_gamma": {"physics.surface_tension": .144},
               "no_surface_tension": {"physics.surface_tension": 0.}, "viscous": {"physics.nu": 4e-5}},
              {"sheet": {"collision_y_m": 0., "axis": "yz"}})
    dx = s["resolutions"][resolution]["diameter"]
    for sign, name in ((-1, "left"), (1, "right")):
        nozzle(s, name, dx, [sign*.0024,.0032,0], [-sign*.6,-.8,0], 1.8, .00125)
    drain(s, [-.007,-.010,-.009], [.007,.006,.009])
    s["visualization"]["views"] = ["yz","iso","xy"]
    return s
