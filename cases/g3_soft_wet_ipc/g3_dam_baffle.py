"""Gravity-driven dam break at two scales, with separate within-scale controls."""
from sphbench.catalog_defaults import scene, wall


def _configuration(resolution, *, micro):
    # Base coordinates below are SI. Under geometric scaling preserve rho*g*H/E.
    scale = 1/8 if micro else 1.
    duration = .160 if micro else .400
    dt = [.0004, .00025, .0002] if micro else [.002, .00125, .001]
    diameters = [scale*d for d in (.005, .010/3, .0025)]
    s = scene("g3_dam_baffle", "Released water column striking a clamped vertical baffle",
              resolution, diameters, dt, duration,
              [[-.098*scale, -.008*scale, -.024*scale], [.170*scale, .125*scale, .024*scale]],
              {"soft": {}}, {"dam_baffle": {"body": "baffle", "mean_depth_m": .050*.080/.250*scale}})
    s["physics"].update(surface_tension=.072 if micro else 0., equilibrium_angles=[90., 30.])
    # The foot is fixed just clear of the floor. The 1.8 mm scaled slit is
    # narrower than the finest particle spacing and is measured independently.
    cells = {"base": [2, 10, 4], "standard": [3, 15, 6], "fine": [4, 20, 8]}[resolution]
    s["solids"] = [
        dict(name="baffle", kind="tet", shape="box", lo=[-.004*scale, .0018*scale, -.010*scale],
             hi=[.004*scale, .0468*scale, .010*scale], cells=cells, density_kg_m3=1000.,
             young_Pa=350_000.*scale, poisson=.32, coating_id=1, fixed=False, fixed_below_y_m=.0018*scale),
        wall("tank", "tank", lo=[-.090*scale, 0., -.020*scale], hi=[.160*scale, .115*scale, .020*scale])]
    s["fluid"] = [dict(name="column", shape="box", bounds=[[-.09*scale, 0., -.02*scale],
                                                           [-.04*scale, .08*scale, .02*scale]])]
    s["visualization"].update(views=["slice_xy", "iso", "xy"], comparison_views=["slice_xy", "iso"],
                              fit_active=False, keyframe_times_s=[duration*t for t in (0, .1, .2, .3, .6, 1.)],
                              body_colors={"baffle": "#d68b40", "column": "#1c89bf", "tank": "#7f8991"},
                              body_opacity={"tank": .08, "baffle": 1.}, material_opacity={"0": .1},
                              overlay=[dict(field="tip_dx_m", label="Tip", scale=1000, unit="mm"),
                                       dict(field="elevated_baffle_mass_kg", label="Wet",
                                            scale=1e6 if micro else 1e3, unit="mg" if micro else "g")])
    return s


def build_case(resolution):
    s = _configuration(resolution, micro=False)
    # Both suites use the same builder. Every micro arm shares the complete
    # scaled geometry, camera, preflight thresholds, applied material and clock.
    micro = _configuration(resolution, micro=True)
    wet = {k: micro[k] for k in ("solids", "fluid", "probes", "visualization", "stages", "preflight")}
    wet.update({"physics."+k: v for k, v in micro["resolutions"][resolution].items()})
    wet["physics.surface_tension"] = micro["physics"]["surface_tension"]
    s["arms"].update(
        large_dt={"stages.0.dt_s": 2*s["stages"][0]["dt_s"]},
        light={"solids.0.density_kg_m3": 450.}, rigid={"solids.0.fixed": True},
        hydrophilic=wet,
        hydrophobic={**wet, "physics.equilibrium_angles.1": 135.},
        no_surface_tension={**wet, "physics.surface_tension": 0.})
    return s
