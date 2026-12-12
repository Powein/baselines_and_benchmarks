from sphbench.catalog_defaults import scene, wall


def build_case(resolution):
    swap = {"solids.0.coating_id": 2, "solids.2.coating_id": 1}
    rigid = {"solids.2.kind": "wall", "solids.2.shape": "cylinder_skin"}
    arms = {"soft_wettable_lower": {}, "soft_wettable_upper": swap, "rigid_wettable_lower": rigid,
            "rigid_wettable_upper": dict(swap, **rigid), "no_wetting": {"solids.0.coating_id": 0, "solids.2.coating_id": 0}}
    s = scene("g1_coating_swap", "Finite coated plates with a compressed and withdrawn liquid bridge", resolution,
              [.005/14,.005/21,.005/28], .001, .13, [[-.006,-.001,-.006],[.006,.014,.006]], arms,
              {"coating_swap": {"bodies": ["lower", "upper", "rim"]}}, refine_dt=True)
    # Suppress gravitational drainage to the lower plate. The comparison with
    # the original 1 g protocol keeps the full press/pull/hold trajectory fixed.
    s["physics"].update(equilibrium_angles=[90.,40.,115.], surface_tension=.045, nu=4e-5, kappa=1e5, gravity=0.)
    s["resolutions"][resolution]["dhat"] = .42*s["resolutions"][resolution]["diameter"]
    rings = {"base": 2, "standard": 3, "fine": 4}[resolution]
    s["solids"] = [wall("lower", "plane", lo=[-.006,0,-.006], hi=[.006,0,.006], coating_id=1),
                   wall("rim", "rim", lo=[-.006,0,-.006], hi=[.006,.002,.006]),
                   dict(name="upper", kind="tet", shape="cylinder", radius=.005, height=.0015, center=[0,.00575,0],
                        sections=24, rings=rings, layers=rings, p1_subcells=resolution != "base", fixed_above_y_m=.0065,
                        density_kg_m3=1000., young_Pa=2800., poisson=.36, coating_id=2)]
    # The 58.94 µL trial retained a three-particle-wide bridge on the wettable upper plate.
    # Scaling both radii by 0.75 reduces weight relative to the wetting force at the contact perimeter.
    s["fluid"] = [dict(name="bridge", shape="bridge", radius=.00165, neck_radius=.00135, height=.005, center=[0,.0025,0])]
    dt = s["stages"][0]["dt_s"]
    s["stages"] = [dict(name=name, duration_s=t, dt_s=dt,
                        prescribed_supports=[dict(body="upper", kind="translate", velocity=[0,v,0], origin_m=[0,0,0])])
                   for name,t,v in (("press",.025,-.04),("pull",.070,.1),("hold",.035,0.))]
    s["visualization"].update(views=["xy","iso"], color_by="owner", keyframe_times_s=[0,.025,.05,.075,.095,.13],
                              overlay=[dict(field="upper_transfer_fraction",label="Upper only",scale=100,unit="%"),
                                       dict(field="bridge_kg",label="Bridge",scale=1e6,unit="mg")])
    return s
