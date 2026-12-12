from sphbench.jeske_cases import extended_window, paper_scene


def build_case(resolution):
    length = .0225
    # Both falling jets reach x=0 at the same ballistic time.
    collision_t = .5 * length / (4 * length**.5 / 2**.5)
    collision_y = -.5 * length - .5 * 9.81 * collision_t**2
    spec = paper_scene(__file__, "FluidChain", resolution, length, [9, 13, 17], [.000675, .0009, .000675],
                       .135, [[-.026, -.096, -.026], [.026, .006, .026]], [0, 0, 0],
                       {"reference": {}}, {"sheet": {"collision_y_m": collision_y},
                                           "chain_sections": {"collision_y_m": collision_y}}, ["yz", "xy", "iso"])
    # Restore the downstream extent of the upstream reuse box (10 source length units).
    arm = extended_window(spec, .216, bounds=[[-.026, -10*length, -.026], [.026, .006, .026]])
    # Keep inlet travel per outer step under half a lattice spacing, as in the base run.
    arm["stages.0.dt_s"] = {"base": .000675, "standard": .00045, "fine": .0003375}[resolution]
    spec["arms"]["extended"] = arm
    return spec
