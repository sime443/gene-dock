"""Internal site-out comparisons, paired site uncertainty and disjoint transfer."""

from itertools import combinations

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from .. import ARMS, CONTRASTS, check
from ..benchmark import augmented, independent_points
from ..cohort import Cohort, _mixed
from ..engine import Study, frequency, ridge
from ..metrics import compare, jack, panel
from ..network import walk
from ..studies.analysis import ProjectStudy, _predict
from . import ANALYSES, TRANSFER
from .selection import read_selection


def operators(g):
    """Use symmetry to walk from pathway columns once, irrespective of cohort size."""
    identity = sparse.eye(g.membership.shape[0], format="csr")
    return tuple(walk(g.membership.T.tocsr(), layer.transition(), identity)[0].T.copy()
                 for layer in (g.physical, g.dependency))


def bind_cache(study, ops):
    # Study.projection checks independent forward walks in the primary analysis.
    study.cache = (np.arange(study.x.shape[1]), [(study.x @ op, op) for op in ops])
    return study


def supported(y, sites, mask):
    totals = np.zeros(2, dtype=int)
    count = 0
    for site in np.unique(sites[mask]):
        n = np.bincount(y[mask & (sites == site)], minlength=2)
        if min(n) > 0:
            totals += n
            count += 1
    return count >= 3 and min(totals) >= 10


def training_ok(study, omit):
    train = ~np.isin(study.s, omit)
    common, absent = frequency(study.c.x, study.c.site, omit, 10)
    return (set(study.y[train]) == {0, 1} and common.any()
            and (~common & ~absent).any())


def deletions(study):
    """Two held-out sites share the same refit. Rebuild mixed eligibility on every split."""
    y, s, sites = study.y, study.s, study.sites
    size = (len(sites), len(s))
    pred = {arm: np.full(size, np.nan) for arm in ARMS}
    mixed = np.zeros(size, bool)
    valid = np.ones(len(sites), bool)
    for i, j in combinations(range(len(sites)), 2):
        omit = [sites[i], sites[j]]
        if not training_ok(study, omit):
            valid[[i, j]] = False
            continue
        if not (valid[i] or valid[j]):
            continue
        fold = study.fold(omit)
        te = np.flatnonzero(~fold.train)
        z = {k: ridge(fold.kernels[k], y, fold.train) for k in ARMS}
        for gone, held in ((i, j), (j, i)):
            q = s[te] == sites[held]
            mixed[gone, te[q]] = fold.mixed[te[q]]
            for k in ARMS:
                pred[k][gone, te[q]] = z[k][q]
    estimates = []
    for i, site in enumerate(sites):
        if not valid[i] or not supported(y, s, mixed[i]):
            continue
        scores = {k: v[i] for k, v in pred.items()}
        check(all(np.array_equal(np.isfinite(p), s != site) for p in scores.values()),
              "Incomplete site removal")
        estimates.append(panel(y, s, mixed[i], scores)[1])
    return estimates


def number(value):
    return round(float(value), 7) or 0.0


def summarize(y, sites, mixed, scores, refits=None):
    check(supported(y, sites, mixed), "Insufficient evaluation support")
    stats = compare(y, sites, mixed, scores)
    sample, models, weights, n = panel(y, sites, mixed, scores)
    sample["effective_sites"] = number(sample["effective_sites"])
    sample["maximum_share"] = number(n.max() / n.sum())
    full = refits is not None and len(refits) == len(np.unique(sites))
    for arm in ARMS:
        points, pairs = independent_points(y[mixed], sites[mixed], scores[arm][mixed])
        check(pairs == sample["pairs"] and points == models[arm]["points"],
              "Ranking arithmetic mismatch")
    contrasts = {}
    for name, (first, second) in CONTRASTS.items():
        obs = stats["contrasts"][name]
        net = weights[first][1] - weights[second][1]
        omitted = (net.sum() - net) / (n.sum() - n)
        ci = None
        if full:
            values = [m[first]["auc"] - m[second]["auc"] for m in refits]
            ci = list(map(number, jack(obs["delta"], values)["approx95"]))
        contrasts[name] = dict(delta=number(obs["delta"]), equal=number(obs["equal_delta"]),
                               fixed_95=list(map(number, obs["fixed_95"])),
                               omitted=[number(omitted.min()), number(omitted.max())],
                               refit_95=ci)
    return dict(sample=sample, valid_deletions=None if refits is None else len(refits),
                models={arm: {key: number(models[arm][key]) for key in ("points", "auc")}
                        for arm in ARMS}, comparisons=contrasts)


def internal(sel, g, ops):
    c = sel.cohort(g)
    sites = np.unique(c.site[c.burden > 0])
    smallest = min((int((c.site != site).sum()) for site in sites), default=0)
    support = dict(**sel.flow, mapped=int((c.burden > 0).sum()), sites=len(sites),
                   smallest_training=smallest)

    def skip(reason):
        return dict(flow=support, status=reason, result=None)

    if len(sites) < 3:
        return skip("insufficient_sites")
    if smallest <= 100:
        return skip("insufficient_training")
    for site in sites:
        if len(np.unique(c.y[(c.burden > 0) & (c.site != site)])) < 2:
            return skip("insufficient_classes")
        common, absent = frequency(c.x, c.site, [site], 10)
        if not common.any() or not (~common & ~absent).any():
            return skip("insufficient_features")
    if not supported(c.y, c.site, _mixed(c.x, c.site, 10)):
        return skip("insufficient_pairs")
    study = bind_cache(ProjectStudy(c, g), ops)
    scores = _predict(study)
    return dict(flow=support, status="estimated",
                result=summarize(study.y, study.s, study.mixed[10], scores, deletions(study)))


def transfer(source, target, g, ops):
    """Fit on COAD only. Preserve real READ site codes separately for evaluation."""
    check(source.people.keys().isdisjoint(target.people), "Participant overlap")
    check({v[0] for v in source.people.values()}.isdisjoint(v[0] for v in target.people.values()),
          "Tissue source site overlap")
    a, b = source.cohort(g), target.cohort(g)
    check(len(a.y) > 100, "Transfer training cohort too small")
    # The split is a dataset boundary. No target labels enter model construction.
    boundary = np.r_[np.zeros(len(a.y), int), np.ones(len(b.y), int)]
    combined = Cohort(sparse.vstack([a.x, b.x], format="csr"),
                      np.r_[a.y, np.zeros_like(b.y)], boundary, np.r_[a.loss, b.loss])
    keep = combined.burden > 0
    common = a.x.getnnz(axis=0) * 100 >= len(a.y)
    n_common = combined.x[:, common].getnnz(axis=1)
    mixed = (n_common > 0) & (n_common < combined.burden)
    study = Study.__new__(Study)
    study._bind(g, combined, keep, {10: np.where(mixed[keep], "mixed", "other")})
    check(training_ok(study, [1]), "Missing features or training labels")
    fold = bind_cache(study, ops).fold([1], verify=True)
    test = b.burden > 0
    check(fold.train.sum() == (a.burden > 0).sum() and (~fold.train).sum() == test.sum()
          and np.all(study.s[fold.train] == 0), "Transfer partition mismatch")
    scores = {}
    for arm in ARMS:
        k = fold.kernels[arm]
        scores[arm] = ridge(k, study.y, fold.train)
        check(np.allclose(scores[arm], augmented(k, study.y, fold.train), atol=1e-10, rtol=0),
              "Transfer solver check failed")
    stats = summarize(b.y[test], b.site[test], fold.mixed[~fold.train], scores)
    return dict(flow=dict(**target.flow, mapped=int(test.sum()), sites=len(np.unique(b.site[test])),
                          smallest_training=len(a.y)), status="transfer", result=stats)


def run(folder, codes=ANALYSES):
    from ..cohort import graph
    check(codes and set(codes) <= set(ANALYSES), "Unknown analysis")
    results = {}
    with threadpool_limits(limits=1):
        g = graph()
        ops = operators(g)
        for code in codes:
            print(f"Checking {code}", flush=True)
            if code == TRANSFER:
                results[code] = transfer(read_selection(folder, "COAD"),
                                         read_selection(folder, "READ"), g, ops)
            else:
                results[code] = internal(read_selection(folder, code), g, ops)
    return results
