from sphbench.catalog_defaults import armadillo, p1_coating_arms, scene, wall


def build_case(resolution):
    arms = {"hydrophilic_water": {}, "hydrophobic": {"physics.equilibrium_angles.1": 135.},
            "hydrophilic_viscous": {"physics.nu": 4e-5}, "dry_motion": {"fluid": []},
            "rigid_lift": {"solids.0.fixed": True}}
    arms.update(p1_coating_arms())
    level = .0064
    s = scene("g3_armadillo_dip_lift", "Head-first immersion, withdrawal by a dorsal grip and drainage", resolution,
              [.00080,.00047,.00041], [.001,.0002,.00016], .200,
              [[-.012,-.001,-.009],[.012,.055,.009]], arms,
              {"armadillo_lift": {"body": "armadillo", "level_y_m": level}})
    s["physics"].update(joint_solid="p1" if resolution == "base" else "p2p0", equilibrium_angles=[90.,30.])
    dx, dt = s["resolutions"][resolution]["diameter"], s["stages"][0]["dt_s"]
    s["solids"] = [armadillo(resolution, 2600., rotate_xyz_deg=[0,0,180], translate_m=[0,.0215,0],
                             fixed_bounds_m=[[-.002,.0075,-.007],[.002,.0105,-.0034]]),
                   wall("tank", "tank", lo=[-.011,0,-.008], hi=[.011,.011,.008])]
    s["fluid"] = [dict(name="bath", shape="bath", bounds=[[-.011,0,-.008],[.011,level,.008]],
                       avoid=["armadillo"], clearance_m=.68*dx, mesh_units=True)]
    s["stages"] = [dict(name=name, duration_s=duration, dt_s=dt,
                        prescribed_supports=[dict(body="armadillo", kind="translate", velocity=[0,vy,0],
                                                  origin_m=[0,0,0])])
                   for name, duration, vy in (("immerse_hold",.008,0.), ("lift",.160,.18), ("drain",.032,0.))]
    s["visualization"].update(views=["xy","iso","slice_xy"], comparison_views=["xy","iso"], fit_active=False,
                              body_colors={"bath": "#228cc1", "armadillo": "#c58a52"},
                              body_opacity={"armadillo": 1.}, keyframe_times_s=[0,.008,.088,.128,.168,.200],
                              overlay=[dict(field="residual_mass_kg", label="Retained", scale=1e6, unit="mg"),
                                       dict(field="tip_sag_m", label="Tip sag", scale=1000, unit="mm")])
    return s
