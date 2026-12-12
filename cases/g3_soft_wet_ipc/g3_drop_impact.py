"""Drop onto an initially dry bonded pad. Only the support mask changes for the soft arm."""
from sphbench.catalog_defaults import scene


def build_case(resolution, *, thin_pad=False):
    arms = {"rigid_repellent": {}, "rigid_wettable": {"physics.equilibrium_angles.0": 30.},
            "rigid_neutral": {"physics.equilibrium_angles.0": 90.},
            "no_surface_tension": {"physics.surface_tension": 0.},
            "soft_repellent": {"solids.0.fixed": False}}
    radius, speed = .0015, .55
    thickness = .0018 if thin_pad else .0072
    ymin, ymax = (-.0023, .007) if thin_pad else (-thickness-.0004, .0055)
    s = scene("g3_drop_impact", "Recoil of a water drop on a dry rigid or compliant pad",
              resolution, [.00025, .0001875, .000125], [.000125, .0001, .000075], .072,
              [[-.0056, ymin, -.0056], [.0056, ymax, .0056]], arms,
              {"drop_impact": dict(radius_m=radius, speed_m_s=speed)})
    s["physics"]["equilibrium_angles"] = [150.]
    s["fluid"] = [dict(name="drop", shape="sphere", radius=radius, center=[0., radius+.00075, 0.],
                       velocity_m_s=[0., -speed, 0.])]
    # Extend the bonded layer away from the impact while retaining the surface mesh.
    n = {"base": 12, "standard": 16, "fine": 24}[resolution]
    s["solids"] = [dict(name="pad", shape="box", lo=[-.005, -thickness, -.005], hi=[.005, 0., .005],
                        cells=[n, n//4 if thin_pad else n, n], density_kg_m3=1050., young_Pa=750., poisson=.30,
                        fixed=True, fixed_below_y_m=-thickness)]
    s["visualization"].update(views=["xy", "slice_xy", "iso"], comparison_views=["xy", "slice_xy"],
                              body_opacity={"pad": .9}, body_colors={"pad": "#ce864e", "drop": "#1a80a9"},
                              keyframe_times_s=[0., .004, .011, .019, .032, .072],
                              overlay=[dict(field="spread_factor", label="D / D0"),
                                       dict(field="pad_deflection_m", label="Pad", scale=1000, unit="mm")])
    return s
