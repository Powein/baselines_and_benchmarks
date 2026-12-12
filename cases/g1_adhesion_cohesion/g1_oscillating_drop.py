from sphbench.catalog_defaults import scene


def build_case(resolution):
    radius, aspect = .0018, 1.55
    b = radius / aspect**(1/3)
    arms = {"standard": {}, "high_gamma": {"physics.surface_tension": .144},
            "high_viscosity": {"physics.nu": 4e-5},
            "no_surface_tension": {"physics.surface_tension": 0.}}
    s = scene("g1_oscillating_drop", "Free quadrupole oscillation of a prolate water drop",
              resolution, [.00020, .000144, .00012], [.00010, .000075, .00005], .096,
              [[-.0028]*3, [.0028]*3], arms, {"oscillating_drop": {}})
    s["physics"]["gravity"] = 0.
    s["fluid"] = [dict(name="drop", shape="ellipsoid", center=[0., 0., 0.],
                       semiaxes=[aspect*b, b, b])]
    s["visualization"].update(views=["xy", "slice_xy", "iso"], comparison_views=["xy", "slice_xy"],
                              view_colors={"slice_xy": "speed"}, speed_range_m_s=[0., .32],
                              keyframe_times_s=[0., .012, .024, .036, .048, .096],
                              overlay=[dict(field="axial_ratio", label="a / b")])
    return s
