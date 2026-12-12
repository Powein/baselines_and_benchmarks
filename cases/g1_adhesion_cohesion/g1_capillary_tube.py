import math

from sphbench.catalog_defaults import scene, wall


def build_case(resolution):
    # Change only the wetting angle in the mercury-like analogue to isolate its sign.
    def radius(r):
        return {"solids.1.radius": r, "solids.1.outer_radius": r+.00045, "probes.capillary.radius_m": r}
    arms = {"water_like": {}, "mercury_like": {"physics.equilibrium_angles.1": 140.},
            "neutral_90": {"physics.equilibrium_angles.1": 90.}, "r_small": radius(.0016), "r_large": radius(.0028)}
    s = scene("g1_capillary_tube", "Open annular tube immersed in a finite reservoir", resolution,
              [.00043,.00030,.000215], .0005, .320, [[-.0064,-.0068,-.0064],[.0064,.0116,.0064]],
              arms, {"capillary": {"radius_m": .0022, "entrance_y_m": -.0054, "wall_thickness_m": .00045, "coating_id": 1}},
              refine_dt=True)
    dx = s["resolutions"][resolution]["diameter"]
    s["physics"].update(equilibrium_angles=[90., 30.], surface_tension=.070)
    cup_radius, sections = .0058, 48
    s["solids"] = [wall("cup", "cup", center=[0,-.00175,0], height=.0095, radius=cup_radius, sections=sections),
                   wall("tube", "tube", center=[0,.0028,0], radius=.0022, outer_radius=.00265,
                        height=.0164, sections=32, axial_segments=8, coating_id=0, inner_coating_id=1)]
    # Preserve the verified 60 ms base cloud byte for byte. Finer lattices
    # require the triangle queries in mesh units, especially at the thin lip.
    s["fluid"] = [dict(name="bath", shape="bath", bounds=[[-cup_radius,-.0065,-cup_radius],[cup_radius,0,cup_radius]],
                       radius_m=cup_radius*math.cos(math.pi/sections)-.48*dx, avoid=["tube"], clearance_m=.48*dx,
                       mesh_units=resolution != "base")]
    s["visualization"].update(views=["slice_xy","iso"], slice_half_width_dx=1., body_opacity={"cup":.09,"tube":.12},
                              comparison_views=["slice_xy","iso"], keyframe_times_s=[0.,.03,.06,.10,.20,.32],
                              overlay=[dict(field="rise_m", label="Relative level", scale=1000, unit="mm")])
    return s
