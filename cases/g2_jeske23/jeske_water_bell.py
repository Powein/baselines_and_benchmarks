from sphbench.jeske_cases import paper_scene


def build_case(resolution):
    center_y = (2.9187259674072266 + 2.017160654067993) / 2
    return paper_scene(__file__, "WaterBell", resolution, .0225, [9, 13, 17], [.0012, .0008, .0006],
                       .12, [[-.042, -.048, -.042], [.042, .019, .042]], [0, center_y, 0],
                       {"reference": {}}, {"opposed_bell": {"impact_y_m": 0., "jet_radius_m": .0054}}, ["slice_xy", "iso"])
