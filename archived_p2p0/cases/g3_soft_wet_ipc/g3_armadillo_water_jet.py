import numpy as np

from sphbench.catalog_defaults import armadillo, p1_coating_arms, scene


def build_case(resolution):
    arms = {"hydrophilic": {}, "hydrophobic": {"physics.equilibrium_angles.1": 135.},
            "no_surface_tension": {"physics.surface_tension": 0.},
            "rigid_armadillo": {"solids.0.fixed": True}, "dry_gravity": {"fluid": []}}
    arms.update(p1_coating_arms())
    axis = np.array([-.6, -.8, 0.])
    speed, length = 1.3, .012
    front = np.array([.0062, .0192, .0015])
    s = scene("g3_armadillo_water_jet", "Finite oblique jet striking a foot-clamped Armadillo", resolution,
              [.00036, .00017, .000145], [.0004, .00025, .00020], .032,
              [[-.014,-.002,-.010],[.016,.031,.011]], arms,
              {"armadillo_jet": {"body": "armadillo", "axis": axis.tolist()}})
    s["physics"].update(joint_solid="p1" if resolution == "base" else "p2p0", equilibrium_angles=[90., 30.])
    s["solids"] = [armadillo(resolution, 3600., fixed_below_y_m=.002)]
    s["fluid"] = [dict(name="water", shape="cylinder", radius=.0016, height=length,
                       axis=axis.tolist(), center=(front-.5*length*axis).tolist(), velocity_m_s=(speed*axis).tolist())]
    s["visualization"].update(views=["xy", "iso", "yz"], comparison_views=["xy", "iso"], fit_active=False,
                              body_colors={"water": "#228cc1", "armadillo": "#c58a52"},
                              body_opacity={"armadillo": 1.}, keyframe_times_s=[0,.003,.007,.012,.020,.032],
                              overlay=[dict(field="ear_deflection_m", label="Ear shift", scale=1000, unit="mm"),
                                       dict(field="attached_mass_kg", label="Near skin", scale=1e6, unit="mg")])
    return s
