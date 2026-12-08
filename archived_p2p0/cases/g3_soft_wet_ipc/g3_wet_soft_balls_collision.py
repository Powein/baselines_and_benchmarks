from sphbench.catalog_defaults import scene


def build_case(resolution):
    arms = {"thin_liquid": {}, "thick_liquid": {"physics.nu": 1e-3}, "dry": {"fluid": []},
            "no_wetting": {"physics.equilibrium_angles.0": 90.}}
    # Replay the original curved-element experiment on the same nodal geometry.
    arms.update({"p2_"+name: {**values, "physics.joint_solid": "p2p0"} for name, values in arms.items()})
    speed, radius, offset = .75, .003, .00425
    s = scene("g3_wet_soft_balls_collision", "Head-on collision of two freely translating film-coated gel balls",
              resolution, [.00040,.000215,.00019], [.00025,.00020,.00015], .018,
              [[-.015,-.005,-.005],[.015,.005,.005]], arms,
              {"ball_collision": {"bodies": ["left","right"], "impact_speed_m_s": 2*speed}})
    s["physics"].update(joint_solid="p1", gravity=0., nu=1e-5, equilibrium_angles=[30.])
    dx = s["resolutions"][resolution]["diameter"]
    for name, direction in (("left",1), ("right",-1)):
        center, velocity = [-direction*offset,0,0], [direction*speed,0,0]
        s["solids"].append(dict(name=name, shape="sphere", center=center, radius=radius,
                               cells={"base": 4,"standard": 4,"fine": 6}[resolution], p1_subcells=resolution != "base",
                               velocity_m_s=velocity,
                                density_kg_m3=1050., young_Pa=3200., poisson=.38))
        s["fluid"].append(dict(name=name+"_film", shape="spherical_shell", center=center,
                               inner_radius=radius+.55*dx, outer_radius=radius+.55*dx+.00075, velocity_m_s=velocity))
    s["visualization"].update(views=["xy","slice_xy","iso"], comparison_views=["xy","slice_xy"], fit_active=False,
                              body_colors={"left": "#a36c39", "right": "#cf9657",
                                           "left_film": "#237ea7", "right_film": "#429ba9"},
                              body_opacity={"left": 1., "right": 1.}, keyframe_times_s=[0,.0012,.003,.006,.010,.018],
                              overlay=[dict(field="axial_compression", label="Compression", scale=100, unit="%"),
                                       dict(field="bridge_mass_kg", label="Bridge", scale=1e6, unit="mg")])
    return s
