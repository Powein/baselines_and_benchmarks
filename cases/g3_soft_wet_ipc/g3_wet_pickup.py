"""A translating upper platen can lift the free P1 block only through liquid."""
from sphbench.catalog_defaults import scene, wall


def build_case(resolution):
    arms = {"hydrophilic": {}, "hydrophobic": {"physics.equilibrium_angles.1": 135.},
            "no_surface_tension": {"physics.surface_tension": 0.},
            "viscous": {"physics.nu": 1e-4}, "dry": {"fluid": []}}
    s = scene("g3_wet_pickup", "Wet pick-up and release of a free soft block",
              resolution, [.0002, .00015, .0001], [.0002, .000125, .0001], .100,
              [[-.004, -.0005, -.003], [.004, .011, .003]], arms,
              {"pickup": {"bodies": ["block", "plate", "floor"]}})
    s["physics"].update(equilibrium_angles=[55., 30., 110.], nu=8e-6)
    # A clearance slightly greater than the coarsest IPC support avoids an
    # artificial initial impulse from the floor. The block has no fixed DOFs.
    bottom, top = .00008, .00168
    cells = {"base": [6, 4, 6], "standard": [9, 6, 9], "fine": [12, 8, 12]}[resolution]
    s["solids"] = [
        dict(name="block", kind="tet", shape="box", lo=[-.0012, bottom, -.0012], hi=[.0012, top, .0012],
             cells=cells, density_kg_m3=950., young_Pa=2000., poisson=.32),
        wall("plate", "box", lo=[-.002, top+.0016, -.002], hi=[.002, top+.002, .002], coating_id=1),
        wall("floor", "plane", lo=[-.0035, 0, -.0035], hi=[.0035, 0, .0035], coating_id=2)]
    s["fluid"] = [dict(name="drop", shape="cylinder", center=[0, top+.0006, 0],
                       radius=.0012, height=.0012)]
    dt = s["stages"][0]["dt_s"]
    s["stages"] = [dict(name=name, duration_s=duration, dt_s=dt,
                        prescribed_supports=[dict(body="plate", kind="translate", velocity=[0, vy, 0],
                                                  origin_m=[0, 0, 0])])
                   for name, duration, vy in (("press", .008, -.075), ("hold", .004, 0.),
                                              ("lift", .060, .12), ("observe", .028, 0.))]
    s["visualization"].update(views=["xy", "slice_xy", "iso"], comparison_views=["xy", "slice_xy"],
                              fit_active=False, keyframe_times_s=[0, .012, .022, .042, .072, .100],
                              body_colors={"block": "#d68b40", "plate": "#596e7a", "floor": "#7f8991",
                                           "drop": "#1c89bf"},
                              overlay=[dict(field="block_lift_m", label="Lift", scale=1000, unit="mm"),
                                       dict(field="plate_kg", label="On plate", scale=1e6, unit="mg")])
    return s
