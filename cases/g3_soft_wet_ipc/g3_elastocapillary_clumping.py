"""Two vertically clamped strips with a transverse liquid bridge."""
from sphbench.catalog_defaults import scene


def build_case(resolution):
    arms = {"hydrophilic": {}, "hydrophobic": {"physics.equilibrium_angles.0": 135.},
            "no_surface_tension": {"physics.surface_tension": 0.},
            "dry": {"fluid": []}, "rigid": {"solids.0.fixed": True, "solids.1.fixed": True}}
    s = scene("g3_elastocapillary_clumping", "Suspended flexible strips joined by a liquid bridge",
              resolution, [.0004, .0024/9, .0002], [.0004, .0002, .0001], .100,
              [[-.004, -.0055, -.003], [.004, .007, .003]], arms,
              {"clumping": {"bodies": ["left", "right"]}})
    s["physics"].update(equilibrium_angles=[30.], nu=1e-5)
    # Rotate the entire P1 lattice as well as the geometry, preserving twofold symmetry.
    # Keep a dry tail below the bridge footprint so that contact need not
    # squeeze a film below one resolved particle layer.
    cells = {"base": [2, 20, 8], "standard": [3, 30, 12], "fine": [4, 40, 16]}[resolution]
    s["solids"] = [dict(name=name, kind="tet", shape="box", cells=cells,
                        lo=[-.002, -.0064*2/3, -.002], hi=[-.0012, .0064, .002],
                        rotate_xyz_deg=[0, angle, 0], fixed=False, fixed_above_y_m=.0064,
                        density_kg_m3=1000., young_Pa=10_000., poisson=.32)
                   for name, angle in (("left", 0), ("right", 180))]
    s["fluid"] = [dict(name="bridge", shape="cylinder", axis=[1, 0, 0], center=[0, .0028, 0],
                       radius=.0016, height=.0024)]
    s["visualization"].update(views=["xy", "slice_xy", "iso"], comparison_views=["xy", "iso"],
                              fit_active=False, keyframe_times_s=[0, .006, .016, .032, .060, .100],
                              body_colors={"left": "#d68b40", "right": "#d68b40", "bridge": "#1c89bf"},
                              overlay=[dict(field="tip_gap_m", label="Tip gap", scale=1000, unit="mm"),
                                       dict(field="ss_active_terms", label="IPC terms")])
    return s
