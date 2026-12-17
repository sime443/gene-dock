"""Fixed prostate research comparison on a separately qualified target cohort.

The caller is responsible for confirming source, outcome definition, sequencing
coverage, site provenance and absence of participant overlap before evaluation.
No target outcomes are used in fitting. Only paired aggregate results leave here.
"""

from fractions import Fraction
from math import fsum

import numpy as np
from threadpoolctl import threadpool_limits

from .. import check
from ..adaptive.selection import additions
from ..adaptive.transport import target_fold
from ..benchmark import independent_points
from .inference import site_intervals
from ..engine import ridge
from ..metrics import pairs, wins
from ..series.analysis import operators, supported


MODELS = ("anchor", "genes", "physical", "gene_physical")
COMPARISONS = {
    "primary": ("gene_physical", "genes"),
    "vs_physical": ("gene_physical", "physical"),
    "vs_anchor": ("gene_physical", "anchor"),
}


def _check_inputs(source, target, g):
    check(source is not target and source.x is not target.x,
          "A separate target cohort is required.")
    for cohort in (source, target):
        check(cohort.y.shape == cohort.site.shape == cohort.loss.shape == (cohort.x.shape[0],)
              and cohort.x.shape[1] == g.membership.shape[0]
              and np.all(cohort.x.data == 1) and cohort.x.has_canonical_format
              and np.isfinite(cohort.loss).all() and (cohort.loss >= 0).all(),
              "Invalid or misaligned cohort.")
    check(len(source.y) > 100 and np.isin(source.y, [0, 1]).all()
          and set(source.y[source.burden > 0]) == {0, 1},
          "Insufficient source support.")
    check(target.site.dtype.kind in "iu" and (target.site >= 0).all()
          and len(np.unique(target.site[target.burden > 0])) >= 3,
          "Require mapped target profiles from at least three collection sites.")


def _predict(source, target, g):
    """Build source-only training kernels, then score mapped target profiles."""
    f, masked = target_fold(source, target, g, operators(g))
    check((masked[~f.train] == 0).all(), "Target labels were not masked.")
    scores = {}
    for name, term in additions(f):
        if name in MODELS:
            scores[name] = ridge(f.anchor + term, masked, f.train)
            if len(scores) == len(MODELS):
                break
    check(tuple(scores) == MODELS, "Unexpected recipe list.")
    return f.mixed[~f.train], scores


def _summarize(target, mixed, scores, *, legacy=False):
    """Use the target's real sites only after all four predictions are fixed."""
    mapped = target.burden > 0
    check(np.isin(target.y, [0, 1]).all(), "Invalid target labels.")
    y, s = target.y[mapped].astype(int), target.site[mapped]
    check(mixed.shape == y.shape and mixed.dtype == bool and supported(y, s, mixed),
          "Require three informative target sites and ten paired people per outcome.")
    a, b, group = pairs(y, s, mixed)
    counts = np.bincount(group)
    shares = counts / len(a)
    sample = dict(eligible=len(target.y), mapped=len(y), mixed=int(mixed.sum()),
                  paired_people=len(np.unique(np.r_[a, b])),
                  positive=len(np.unique(a)), negative=len(np.unique(b)),
                  informative_sites=len(counts), pairs=len(a),
                  effective_sites=len(a)**2 / sum(int(c)**2 for c in counts),
                  maximum_share=float(shares.max()))
    models, ranked = {}, {}
    for name in MODELS:
        pred = scores[name]
        check(pred.shape == y.shape and np.isfinite(pred).all(), "Invalid target predictions.")
        points, n = independent_points(y[mixed], s[mixed], pred[mixed])
        ranked[name] = wins(pred[a] - pred[b])
        by_site = np.bincount(group, weights=ranked[name])
        check(n == len(a) and points == by_site.sum(), "Unmatched within-site rankings.")
        models[name] = dict(points=points, auc=points/n, equal=fsum(by_site / counts) / len(counts))
    # Compute signed differences directly before aggregation. Half-points are
    # exactly representable. Equal-site differences use fractions to preserve
    # zero under cancellation across differently sized sites.
    differences, nets = {}, {}
    for key, (first, second) in COMPARISONS.items():
        diff = ranked[first] - ranked[second]
        net = np.bincount(group, weights=diff)
        nets[key] = net
        omitted = (net.sum() - net) / (len(a) - counts)
        equal = sum(Fraction(int(2*x), 2*int(n)) for x,n in zip(net, counts, strict=True))
        differences[key] = dict(delta=float(net.sum() / len(a)), equal=float(equal / len(counts)),
                                omit=[float(omitted.min()), float(omitted.max())],
                                gained=float(np.maximum(diff, 0).sum()),
                                lost=float(np.maximum(-diff, 0).sum()))
    limits, info = site_intervals(counts, nets, legacy=legacy)
    info["gain"] = str(Fraction(int(2 * nets["primary"].sum()), 2 * len(a)))
    for key in COMPARISONS:
        differences[key]["fixed"] = limits[key]
    return dict(sample=sample, models=models, differences=differences, resampling=info)


def evaluate(source, target, g, *, legacy=False):
    """Return the locked four-model comparison, with no fallback to pooled pairs."""
    _check_inputs(source, target, g)
    with threadpool_limits(limits=1):
        mixed, scores = _predict(source, target, g)
        return _summarize(target, mixed, scores, legacy=legacy)
