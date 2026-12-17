"""Two nested, site-separated selection policies. Validation scores stay in memory."""

from fractions import Fraction
from itertools import combinations

import numpy as np

from .. import check
from ..diagnostics.folds import fold
from ..engine import ridge
from ..metrics import pairs, wins
from ..network import kernel
from ..series.analysis import supported, training_ok
from . import ARMS, REFERENCE

FALLBACK = ("anchor", "anchor", False)


def additions(f):
    """Yield candidates in the declared tie order. Only the rare term changes."""
    e, p, g = kernel(f.rare), f.path, f.graph
    empty = np.diag(p) == 0
    yield "anchor", 0
    yield "genes", e
    yield "path", p
    yield "direct", .5 * (e + p + e * (empty[:, None] & empty))
    yield "quarter", .25 * g
    yield "physical", f.physical
    yield "dependency", f.dependency
    yield "graph", g
    yield "hybrid", .5 * (e + g)
    yield "gene_physical", .5 * (e + f.physical)
    yield "gene_dependency", .5 * (e + f.dependency)
    yield "squared", g * g
    yield "gene_squared", .5 * (e + g * g)


def fit(f, y):
    scores = {arm: ridge(f.anchor + extra, y, f.train) for arm, extra in additions(f)}
    check(tuple(scores) == ARMS, "Candidate list changed")
    return scores


def choose(y, s, mixed, scores):
    """Use only the inner validation rows. Exact rational arithmetic resolves ties."""
    if not supported(y, s, mixed):
        return FALLBACK
    a, b, group = pairs(y, s, mixed)
    n = np.bincount(group)
    objectives = {}
    for arm in ARMS:
        v = scores[arm]
        check(np.isfinite(v[mixed]).all(), "Missing inner score")
        half_points = 2 * wins(v[a] - v[b])
        totals = np.bincount(group, weights=half_points).astype(int)
        per_pair = Fraction(int(totals.sum()), 2 * len(a))
        per_site = sum(Fraction(int(t), 2 * int(m)) for t, m in zip(totals, n, strict=True)) / len(n)
        objectives[arm] = (per_pair, per_site)
    base = objectives["anchor"]

    def best(menu):
        eligible = [k for k in menu if k == "anchor" or
                    (objectives[k][0] > base[0] and objectives[k][1] > base[1])]
        return max(eligible, key=lambda k: sum(objectives[k]))

    return best(REFERENCE), best(ARMS), True


def nested(study, ops, *, selector=None, fallback=FALLBACK):
    """Inner folds exclude both sites. A shared solve predicts each role separately."""
    if selector is None:
        selector = choose
    y, s, sites = study.y, study.s, study.sites
    size = (len(sites), len(s))
    admissible = np.ones(len(sites), bool)
    mixed = np.zeros(size, bool)
    preds = {k: np.full(size, np.nan) for k in ARMS}
    for i, j in combinations(range(len(sites)), 2):
        omit = [sites[i], sites[j]]
        if not training_ok(study, omit):
            admissible[[i, j]] = False
            continue
        if not (admissible[i] or admissible[j]):
            continue
        f = fold(study, ops, omit)
        te = np.flatnonzero(~f.train)
        predicted = fit(f, y)
        for outer, inner in ((i, j), (j, i)):
            sub = s[te] == sites[inner]
            ix = te[sub]
            mixed[outer, ix] = f.mixed[ix]
            for key in ARMS:
                preds[key][outer, ix] = predicted[key][sub]
    result = {}
    for i, held in enumerate(sites):
        if not admissible[i]:
            result[held] = fallback
            continue
        training = s != held
        check(all(np.array_equal(np.isfinite(p[i]), training) for p in preds.values()),
              "Unexpected inner coverage")
        result[held] = selector(y[training], s[training], mixed[i, training],
                                {k: v[i, training] for k, v in preds.items()})
    return result
