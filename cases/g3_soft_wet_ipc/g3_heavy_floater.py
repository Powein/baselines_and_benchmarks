"""A free, negatively buoyant P1 sphere released just above a shallow bath."""
from sphbench.assets.walls import wall_mesh
from sphbench.catalog_defaults import scene, wall


def build_case(resolution, *, repellent_bed=False):
    arms = {"hydrophobic": {}, "hydrophilic": {"physics.equilibrium_angles.1": 30.},
            "no_surface_tension": {"physics.surface_tension": 0.}}
    radius, width, depth = .0016, .0108, .0048
    limits = [-width/2, -depth, -width/2], [width/2, 0., width/2]
    s = scene("g3_heavy_floater", "Wetting controls flotation of a sphere heavier than water",
              resolution, [.0004, .0003, .0002], [.0004, .00025, .0002], .200 if repellent_bed else .120,
              [[-.0058, -.0052, -.0058], [.0058, .004, .0058]], arms,
              {"flotation": dict(radius_m=radius, floor_y_m=-depth, surface_y_m=0.)})
    s["physics"].update(equilibrium_angles=[90., 140.], nu=4e-6)
    s["fluid"] = [dict(name="water", shape="box", bounds=limits)]
    tank = wall("tank", "tank", lo=limits[0], hi=[width/2, .003, width/2])
    if repellent_bed:
        # Diagnostic replay only. The coating also lifts the bulk pool off the floor.
        s["physics"]["equilibrium_angles"].append(160.)
        tank["coating_id"] = [2 if ny > .99 else 0 for ny in wall_mesh(tank).face_normals[:, 1]]
    s["solids"] = [tank,
                   dict(name="bead", shape="sphere", center=[0., radius+.00008, 0.],
                        radius=radius, cells={"base": 4, "standard": 6, "fine": 8}[resolution],
                        density_kg_m3=1450., young_Pa=8000., poisson=.32, coating_id=1)]
    s["visualization"].update(views=["slice_xy", "iso", "xy"], comparison_views=["slice_xy", "iso"],
                              body_opacity={"tank": .06, "bead": 1.}, fit_active=False,
                              body_colors={"bead": "#d27736", "water": "#1f83a9"},
                              keyframe_times_s=[0., .012, .024, .048] + ([.120, .200] if repellent_bed else [.084, .120]),
                              overlay=[dict(field="floor_gap_m", label="Bed gap", scale=1000, unit="mm")])
    return s
