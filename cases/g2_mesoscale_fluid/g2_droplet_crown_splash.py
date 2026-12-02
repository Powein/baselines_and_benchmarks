import math

from sphbench.catalog_defaults import scene, wall


def build_case(resolution):
    s = scene("g2_droplet_crown_splash", "Normal drop impact into a fixed-mass shallow tank", resolution,
              [.00075,.00032,.00021], .0001, .012, [[-.0075,-.0035,-.0075],[.0075,.009,.0075]],
              {"standard_water": {}, "low_gamma": {"physics.surface_tension": .024},
               "no_surface_tension": {"physics.surface_tension": 0.}, "high_viscosity": {"physics.nu": 4e-5}},
              {"crown": {"level_y_m": 0., "drop_radius_m": .0022, "cup_radius_m": .0075, "rim_y_m": .002}})
    dx = s["resolutions"][resolution]["diameter"]
    s["solids"] = [wall("cup", "cup", radius=.0075, height=.005, center=[0,-.0005,0], sections=48)]
    s["fluid"] = [dict(name="pool", shape="bath", bounds=[[-.0075,-.003,-.0075],[.0075,0,.0075]],
                       radius_m=.0075*math.cos(math.pi/48)-.48*dx, avoid=[], clearance_m=.48*dx),
                  dict(name="drop", shape="sphere", center=[0,.0027,0], radius=.0022, velocity_m_s=[0,-2.4,0])]
    return s
