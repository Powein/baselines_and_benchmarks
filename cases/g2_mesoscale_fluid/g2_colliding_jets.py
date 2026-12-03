import math

from sphbench.catalog_defaults import drain, nozzle, scene


def build_case(resolution):
    s = scene("g2_colliding_jets", "Two oblique round jets intersect above an open drain", resolution,
              [.00036,.00027,.000216], [.00032,.00024,.000192], .02688,
              [[-.012,-.024,-.014],[.012,.010,.014]],
              {"standard_water": {}, "high_gamma": {"physics.surface_tension": .144},
               "no_surface_tension": {"physics.surface_tension": 0.}, "viscous": {"physics.nu": 4e-5}},
              {"sheet": {"collision_y_m": 0., "axis": "yz"}, "nozzle_backflow": {"walls": ["left","right"]}})
    dx = s["resolutions"][resolution]["diameter"]
    half_angle = math.radians(28)
    for sign, name in ((-1, "left"), (1, "right")):
        direction = [-sign*math.sin(half_angle), -math.cos(half_angle), 0.]
        nozzle(s, name, dx, [-.006*d for d in direction], direction, 1.125, .0015)
    drain(s, *s["visualization"]["bounds_m"])
    s["visualization"].update(views=["yz","xy","iso"], comparison_views=["yz","xy","iso"],
                              overlay=[dict(field="sheet_width_m", label="Merged width", scale=1000, unit="mm")])
    return s
