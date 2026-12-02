from sphbench.catalog_defaults import scene, wall


def build_case(resolution):
    arms = {"angle_60": {}, **{f"angle_{a}": {"physics.equilibrium_angles.0": a} for a in (30, 90, 120, 140)},
            "no_surface_tension": {"physics.surface_tension": 0.}}
    s = scene("g1_sessile_drop", "Hemisphere relaxing on a coated plane", resolution, [.00025,.00016,.00010],
              .00032, .040, [[-.0065,-.0004,-.0065],[.0065,.0045,.0065]], arms, {"sessile": {"floor_y_m": 0.}}, refine_dt=True)
    s["physics"]["equilibrium_angles"] = [60.]
    s["fluid"] = [dict(name="drop", shape="hemisphere", center=[0,0,0], radius=.002)]
    s["solids"] = [wall("plate", "plane", lo=[-.009,0,-.009], hi=[.009,0,.009])]
    s["visualization"].update(views=["xy","iso"], overlay=[dict(field="apparent_angle_deg", label="Apparent angle", unit="deg")])
    return s
