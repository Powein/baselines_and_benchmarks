from sphbench.catalog_defaults import drain, nozzle, scene, wall


def build_case(resolution):
    s = scene("g2_water_bell", "Round jet impinging on a shallow conical cap on a narrow stem", resolution,
              [.00065,.00032,.00020], .0000625, .020, [[-.011,-.009,-.011],[.011,.005,.011]],
              {"standard_bell": {}, "low_gamma": {"physics.surface_tension": .036},
               "high_gamma_closed": {"physics.surface_tension": .144}, "no_surface_tension": {"physics.surface_tension": 0.},
               "speed_sweep": {"emitters.0.velocity.1": -2.8}},
              {"bell": {"rim_y_m": 0., "target_radius_m": .0032}})
    dx = s["resolutions"][resolution]["diameter"]
    s["solids"] = [wall("post", "cone_post", center=[0,0,0], radius=.0032, height=.004, sections=32,
                        stem_radius=.001, cap_angle_deg=12., rim_thickness_m=.0004)]
    nozzle(s, "inlet", dx, [0,.0019,0], [0,-1,0], 2.2, .0016, max_speed=2.8)
    drain(s, [-.011,-.008,-.011], [.011,.005,.011])
    return s
