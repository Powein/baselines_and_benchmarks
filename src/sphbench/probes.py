"""Frame probes receive portable SI data and keep only their own reduction state."""
from importlib.metadata import entry_points

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree


def components(points, dx):
    pairs = cKDTree(points).query_pairs(1.65*dx, output_type="ndarray").T
    graph = coo_matrix((np.ones(pairs.shape[1], bool), pairs), shape=(len(points), len(points)))
    return connected_components(graph, directed=False)


class Probe:
    def __init__(self, fn, options, case, trajectory, run):
        self.fn, self.options, self.case, self.tr, self.run = fn, options, case, trajectory, run
        self.dx = case["physics"]["diameter"]
        self.state, self.summary = {}, {}
        self.index = 0

    def sample(self, i, frame):
        self.index = i
        return self.fn(self, frame, self.options)

    def peak(self, key, value):
        last = self.summary.setdefault(key, None)
        if value is not None and (last is None or last < value):
            self.summary[key] = value

    def fluid(self, f):
        ids = np.flatnonzero(f.active_fluid)
        return f.x[ids], self.tr.data["mass"][ids]

    def faces(self, name):
        g = next(g for g in self.case["groups"] if g["name"] == name)
        tri = self.tr.data["tri"]
        return tri[self.tr.data["body_id"][tri[:, 0]] == g["id"]]


def _functions(case):
    from . import probes_group1 as g1, probes_group2 as g2, probes_group3 as g3
    from . import probes_group4 as g4, probes_soft_cases as soft, probes_free_surface as free
    builtin = {f.__name__: f for f in (g1.sessile, g1.capillary, g1.cube, g1.coalescence, g1.coating_swap,
                                        g2.crown, g2.sphere, g2.sheet, g2.bell, g2.nozzle_backflow,
                                        g2.sphere_tail, g2.chain_sections, g2.opposed_bell,
                                        g3.armadillo_jet, g3.armadillo_lift, g3.ball_collision,
                                        g4.duck_motion, g4.sponge_squeeze, g4.screen_drainage, g4.wet_ducks,
                                        soft.clumping, soft.dam_baffle, soft.pickup,
                                        free.oscillating_drop, free.flotation, free.drop_impact)}
    for name, options in case["probes"].items():
        fn = builtin.get(name)
        if fn is None:
            matches = list(entry_points(group="sphbench.probes", name=name))
            if len(matches) != 1:
                raise ValueError(f"Expected one installed sphbench.probes plugin named {name}")
            fn = matches[0].load()
        yield fn, options


def load_probes(case, trajectory, run):
    return [Probe(fn, options, case, trajectory, run) for fn, options in _functions(case)]


def comparison_columns(case, summaries):
    for fn, options in _functions(case):
        compare = getattr(fn, "compare", None)
        if compare is not None:
            compare(summaries, options)
