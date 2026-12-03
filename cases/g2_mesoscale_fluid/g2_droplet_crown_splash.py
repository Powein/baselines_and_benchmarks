import math

from sphbench.catalog_defaults import scene, wall


def build_case(resolution):
    radius, depth, drop, rim = .0105, .0018, .0024, .002
    s = scene("g2_droplet_crown_splash", "Normal drop impact into an open shallow circular pool", resolution,
              [.00042, .00030, .00021], [.000125, .0000875, .0000625], .0105,
              [[-.014,-.0022,-.014],[.014,.011,.014]],
              {"standard_water": {}, "low_gamma": {"physics.surface_tension": .024},
               "no_surface_tension": {"physics.surface_tension": 0.}, "high_viscosity": {"physics.nu": 4e-5}},
              {"crown": {"level_y_m": 0., "drop_radius_m": drop, "cup_radius_m": radius, "rim_y_m": rim}})
    dx = s["resolutions"][resolution]["diameter"]
    sections = 64
    s["solids"] = [wall("cup", "cup", radius=radius, height=depth+rim, center=[0,(rim-depth)/2,0], sections=sections)]
    s["fluid"] = [dict(name="pool", shape="bath", bounds=[[-radius,-depth,-radius],[radius,0,radius]],
                       radius_m=radius*math.cos(math.pi/sections)-.48*dx, avoid=[], clearance_m=.48*dx),
                  dict(name="drop", shape="sphere", center=[0,drop+.00085,0], radius=drop, velocity_m_s=[0,-3.2,0])]
    s["visualization"].update(views=["xy","iso","xz"], keyframe_times_s=[0.,.001,.0025,.0045,.007,.0105],
                              overlay=[dict(field="crown_height_m", label="Pool rim height", scale=1000, unit="mm")])
    return s
