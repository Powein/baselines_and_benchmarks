from sphbench.jeske_cases import paper_scene


def build_case(resolution):
    length = .0225
    # Both falling jets reach x=0 at the same ballistic time.
    collision_t = .5 * length / (4 * length**.5 / 2**.5)
    collision_y = -.5 * length - .5 * 9.81 * collision_t**2
    return paper_scene(__file__, "FluidChain", resolution, length, [9, 13, 17], [.000675, .0009, .000675],
                       .135, [[-.026, -.096, -.026], [.026, .006, .026]], [0, 0, 0],
                       {"reference": {}}, {"sheet": {"collision_y_m": collision_y},
                                            "chain_sections": {"collision_y_m": collision_y}}, ["yz", "xy", "iso"])
