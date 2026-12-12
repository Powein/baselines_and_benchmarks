import math

from sphbench.catalog_defaults import drain, nozzle, scene, wall


def build_case(resolution):
    radius, angle, stem, height, lip = .0035, 58., .001, .004, .0004
    apex = radius * math.tan(math.radians(angle))
    s = scene("g2_water_bell", "Round jet impinging on a downward-sloping conical cap on a narrow stem", resolution,
              [.000336,.00024,.000192], [.000168,.00012,.000096], .0672,
              [[-.032,-.078,-.032],[.032,.015,.032]],
              {"standard_bell": {}, "low_gamma": {"physics.surface_tension": .036},
               "high_gamma_closed": {"physics.surface_tension": .144}, "no_surface_tension": {"physics.surface_tension": 0.},
               "speed_sweep": {"emitters.0.velocity.1": -1.25}},
              {"bell": {"rim_y_m": 0., "target_radius_m": radius, "cap_angle_deg": angle, "stem_radius_m": stem,
                        "post_height_m": height, "rim_thickness_m": lip}, "nozzle_backflow": {"walls": ["inlet"]}})
    dx = s["resolutions"][resolution]["diameter"]
    s["solids"] = [wall("post", "cone_post", center=[0,0,0], radius=radius, height=height, sections=48,
                        stem_radius=stem, cap_angle_deg=angle, rim_thickness_m=lip)]
    nozzle(s, "inlet", dx, [0,apex+.005,0], [0,-1,0], 1., .002, max_speed=1.25)
    drain(s, *s["visualization"]["bounds_m"])
    s["visualization"].update(views=["xy","slice_xy","iso"], comparison_views=["xy","slice_xy"],
                              keyframe_times_s=[0.,.01344,.02688,.04032,.05376,.0672], overlay=[
        dict(field="bell_radius_m", label="Sheet radius", scale=1000, unit="mm")])
    return s
