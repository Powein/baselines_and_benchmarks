from sphbench.catalog_defaults import scene


def build_case(resolution):
    # Keep physical separation and impact velocity fixed under spatial refinement.
    r, gap = .0016, 1.8*.00028
    s = scene("g1_droplet_coalescence", "Gently approaching drops in zero gravity", resolution,
              [.00028,.000175,.000112], .00032, .040, [[-.004,-.0028,-.0028],[.004,.0028,.0028]],
              {"water_merge": {}, "viscous_merge": {"physics.nu": 4e-5},
               "asymmetric_radii": {"fluid.1.radius": .0012, "fluid.1.center.0": .0012+gap/2},
               "no_surface_tension": {"physics.surface_tension": 0.}}, {"coalescence": {"neck_x_m": 0.}}, refine_dt=True)
    s["physics"]["gravity"] = 0.
    s["fluid"] = [dict(name=name, shape="sphere", radius=r, center=[sign*(r+gap/2),0,0],
                       velocity_m_s=[-sign*.08,0,0]) for name, sign in (("left",-1),("right",1))]
    s["visualization"].update(views=["xy","iso"], body_colors={"left":"#1874ba","right":"#e47b24"},
                              overlay=[dict(field="neck_radius_m", label="Neck", scale=1000, unit="mm"),
                                       dict(field="components", label="Components")])
    return s
