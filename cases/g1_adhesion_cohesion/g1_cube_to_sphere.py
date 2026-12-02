from sphbench.catalog_defaults import scene


def build_case(resolution):
    s = scene("g1_cube_to_sphere", "A free cubic water volume in zero gravity", resolution,
              [.0004,.00025,.00016], .00025, .036, [[-.003]*3,[.003]*3],
              {"standard": {}, "high_gamma": {"physics.surface_tension": .144},
               "high_viscosity": {"physics.nu": 4e-5}, "no_surface_tension": {"physics.surface_tension": 0.}},
              {"cube": {}}, refine_dt=True)
    s["physics"]["gravity"] = 0.
    s["visualization"].update(views=["slice_xy","iso"], view_colors={"slice_xy":"density"}, density_ratio_range=[.65,1.1],
                              slice_half_width_dx=.9, overlay=[dict(field="sphericity", label="Sphericity")])
    s["fluid"] = [dict(name="cube", shape="box", bounds=[[-.002]*3,[.002]*3])]
    return s
