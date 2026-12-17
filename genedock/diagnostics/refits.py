"""Reclassify and refit the primary comparison after deleting one collection site."""

from itertools import combinations

import numpy as np

from .. import check
from ..benchmark import independent_points
from ..engine import ridge
from ..metrics import jack
from ..series.analysis import number, supported, training_ok
from .folds import fold


def estimates(study, ops):
    """Share the training solution between the two orders of a site pair."""
    y, s, sites = study.y, study.s, study.sites
    n = len(sites)
    valid = np.ones(n, bool)
    mixed = np.zeros((n, len(s)), bool)
    path = np.full(mixed.shape, np.nan)
    graph = path.copy()
    for i, j in combinations(range(n), 2):
        omit = [sites[i], sites[j]]
        if not training_ok(study, omit):
            valid[[i, j]] = False
            continue
        if not (valid[i] or valid[j]):
            continue
        f = fold(study, ops, omit)
        te = np.flatnonzero(~f.train)
        p = ridge(f.anchor + f.path, y, f.train)
        g = ridge(f.anchor + f.graph, y, f.train)
        for gone, test in ((i, j), (j, i)):
            which = s[te] == sites[test]
            ix = te[which]
            mixed[gone, ix] = f.mixed[ix]
            path[gone, ix] = p[which]
            graph[gone, ix] = g[which]
    values = []
    for i in range(n):
        mask = mixed[i]
        if not valid[i] or not supported(y, s, mask):
            continue
        check(all(np.array_equal(np.isfinite(a[i]), s != sites[i]) for a in (path, graph)),
              "Incomplete refit")
        gp, total = independent_points(y[mask], s[mask], graph[i, mask])
        pp, again = independent_points(y[mask], s[mask], path[i, mask])
        check(total == again and total > 0, "Unpaired refit")
        values.append((gp - pp) / total)
    return values


def report(values, n, observed):
    """Never extrapolate an interval from an incomplete deletion set."""
    if values is None:
        return None
    result = dict(supported=len(values), total=n, interval=None, limits=None, positive=None)
    if len(values) == n:
        result.update(interval=list(map(number, jack(observed, values)["approx95"])),
                      limits=[number(min(values)), number(max(values))],
                      positive=sum(v > 0 for v in values))
    return result
