"""Y-up open-cell sponge press above a sloped catch tray and a freely moving duck."""
from pathlib import Path

import numpy as np

from sphbench.assets.geometry import exterior
from sphbench.catalog_defaults import scene, wall


def body(name, young, density, y, coating):
    return dict(name=name, shape="tet_mesh", file=str(Path(__file__).with_name(name + ".npz")),
                young_Pa=young, density_kg_m3=density, poisson=.36, coating_id=coating,
                translate_m=[0, y, 0])


def catch_tray():
    # Shared edges join the shallow central well, inclined apron, and open-front box.
    def ring(rx, rz, y):
        return [[-rx, y, -rz], [-rx, y, rz], [rx, y, rz], [rx, y, -rz]]
    points = ring(5.2, 4.1, 0) + ring(5.2, 4.1, 2.6) + ring(12, 10.4, 6.1) + ring(12, 10.4, 32.6)
    tris = [[0, 1, 2], [0, 2, 3]]
    for start in (0, 4, 8):
        for j in range(4):
            if start == 8 and j == 1:  # +Z is the open viewing face
                continue
            a, b = start+j, start+(j+1)%4
            tris.extend([[a, a+4, b+4], [a, b+4, b]])
    return wall("tray", "mesh", vertices=(np.array(points)*.001).tolist(), faces=tris)


def duck_coatings(file):
    # Three pigments on a single waterproof rubber surface share one contact angle.
    with np.load(file, allow_pickle=False) as mesh:
        centers = mesh["x"][exterior(mesh["tets"])].mean(axis=1)*1000
    x, y, z = centers.T
    ids = np.full(len(x), 2)
    ids[(x > 2.03) & (y > 2.1)] = 3
    ids[((x-1.46)**2 + (y-2.96)**2 < .29**2) & (np.abs(z) > .55)] = 4
    return ids.tolist()


def build_case(resolution):
    arms = {"with_surface_tension": {}, "no_surface_tension": {"physics.surface_tension": 0.}}
    s = scene("g4_sponge_squeeze", "Rain, retention and squeeze-out from an open gyroid dome over a free duck",
              resolution, [.00058, .00044, .00035], [.00025, .000125, .000125], .216,
              [[-.013, -.0015, -.011], [.013, .034, .011]], arms,
              {"duck_motion": {"duck": "duck", "floor_y_m": 0.},
               "sponge_squeeze": {"sponge": "sponge", "platen": "platen",
                                  "rack_top_y_m": .01235, "well_half_xz_m": [.0052, .0041],
                                  "rack_bottom_y_m": .01065, "well_lip_y_m": .0026}})
    s["physics"].update(equilibrium_angles=[100., 30., 100., 100., 100.])
    rods = [wall(f"rail_{i}", "cylinder", center=[i*.00345-.01035, .0115, 0],
                 radius=.00085, height=.019, axis=[0, 0, 1], sections=12) for i in range(7)]
    sponge = body("sponge", 3800., 850., .01270, 1)
    duck = body("duck", 64000., 390., .00018, 2)
    duck["coating_id"] = duck_coatings(duck["file"])
    # Drive the upper face of a stiff facing. Its underside can move together with
    # the pore walls and water in the coupled Newton step as their gap closes.
    platen = dict(name="platen", shape="box", lo=[-.0105, .0315, -.0092], hi=[.0105, .0330, .0092],
                  cells=[6, 1, 6], density_kg_m3=1180., young_Pa=2e6, poisson=.32, fixed_above_y_m=.0330)
    s["solids"] = [sponge, duck, catch_tray(), *rods, platen]
    centers = [[0, 22.6, 0], [-4.6, 21.8, .9], [4.7, 21.5, -.6], [-2.3, 21.4, -4.3],
               [2.4, 21.7, 4.1], [2, 22, -4.4], [-2.8, 21.7, 4.6], [-6.5, 25.8, -2.7],
               [6.3, 25.4, 2.5], [-2.2, 26.6, 1.6], [2.7, 26.1, -1.2], [-.3, 26.2, -5.3],
               [.2, 26.9, 5.5], [-5.1, 29.0, 3.9], [5.2, 29.0, -4.0],
               [-4.25, 29.25, -5.75], [4.75, 29.25, 5.25], [7.5, 29.25, 0.], [6.25, 24.5, -3.75],
               [-1.25, 29.25, -2.], [-7.25, 25.5, 2.], [1.5, 29.25, 1.75], [-7.5, 29.25, -.25],
               [-3.75, 25.5, 6.], [3.75, 25., 6.], [2., 29.25, -6.5], [-4., 24.75, -5.75]]
    s["fluid"] = [dict(name="rain", shape="spheres", radius=.00183,
                       centers=(np.array(centers)*.001).tolist(), velocity_m_s=[0, -.18, 0])]
    dt = s["stages"][0]["dt_s"]
    # The rapidly closing wet pores need shorter steps for efficient Newton convergence.
    # The 92.5 ms boundary is also the first checkpoint in the refined part of the press.
    contact_dt = min(dt, .0000625)
    release_dt = min(dt, .000125)
    s["stages"] = [
        dict(name=name, duration_s=duration, dt_s=step, prescribed_supports=[
            dict(body="platen", kind="translate", velocity=[0, vy, 0], origin_m=[0, 0, 0])])
        for name, duration, vy, step in (("rain", .055, 0., dt), ("approach", .025, -.4, dt),
                                         ("squeeze_entry", .012, -.375, dt), ("squeeze_transition", .0005, -.375, contact_dt),
                                         ("squeeze", .0075, -.375, contact_dt), ("hold", .024, 0., contact_dt),
                                         ("retract", .040, .2125, release_dt), ("settle", .052, 0., release_dt))]
    colors = {rod["name"]: "#eff1ec" for rod in rods}
    colors.update(sponge="#ffd12e", duck="#eb3635", tray="#f4f3ed", platen="#f5f4ef", rain="#109ec8")
    s["visualization"].update(views=["xy", "iso", "slice_xy"], comparison_views=["xy", "slice_xy"],
                              fit_active=False, body_colors=colors,
                              coating_colors={"3": "#f77742", "4": "#442627"},
                              body_opacity={name: (.12 if name == "tray" else 1.) for name in colors},
                              keyframe_times_s=[0., .027, .055, .100, .140, .216],
                              overlay=[dict(field="pore_water_kg", label="Pore water", scale=1e6, unit="mg"),
                                       dict(field="duck_com_lift_m", label="Duck lift", scale=1000, unit="mm")])
    return s
