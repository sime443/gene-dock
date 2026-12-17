"""External target scoring, with frozen source choices and pooled target pairs."""

import numpy as np
from scipy import sparse

from .. import check, rng
from ..cohort import Cohort
from ..diagnostics.analysis import _round
from ..diagnostics.folds import fold
from ..engine import Study
from ..metrics import wins
from . import COMPARISONS
from .selection import fit


def paired(y, scores, seed, draws=10000, *, contrasts=COMPARISONS):
    """Within each label resample people, with the same draws for every model."""
    pos, neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    n, m = len(pos), len(neg)
    check(min(n, m) >= 10 and n + m == len(y), "Too few external outcomes")
    check(all(np.isfinite(v).all() and v.shape == y.shape for v in scores.values()),
          "Invalid external predictions")
    points = {k: wins(v[pos, None] - v[None, neg]) for k, v in scores.items()}
    models = {k: dict(points=w.sum(), auc=w.mean()) for k, w in points.items()}
    gen = rng(33, 100, seed)
    left = gen.multinomial(n, np.ones(n)/n, size=draws).astype(float)
    right = gen.multinomial(m, np.ones(m)/m, size=draws).astype(float)
    changes = {}
    for key, (first, second) in contrasts.items():
        d = points[first] - points[second]
        dist = np.sum((left @ d) * right, axis=1) / (n*m)
        changes[key] = dict(delta=d.mean(), fixed=np.quantile(dist, [.025, .975]).tolist(),
                            gained=np.maximum(d, 0).sum(), lost=np.maximum(-d, 0).sum())
    return _round(dict(models=models, differences=changes, positive=n, negative=m, pairs=n*m))


def target_fold(source, target, g, ops):
    """Replace target labels before fitting. The target is one test set without TSS codes."""
    c = Cohort(sparse.vstack((source.x, target.x), format="csr"),
               np.r_[source.y, np.zeros_like(target.y)],
               np.r_[np.zeros(len(source.y), int), np.ones(len(target.y), int)],
               np.r_[source.loss, target.loss])
    study = Study.__new__(Study)
    study._bind(g, c, c.burden > 0, {})
    f = fold(study, ops, [1])
    check(f.train.sum() == (source.burden > 0).sum() and (study.s[f.train] == 0).all()
          and (~f.train).sum() == (target.burden > 0).sum(), "External split mismatch")
    return f, study.y


def target_predictions(source, target, g, ops):
    f, y = target_fold(source, target, g, ops)
    keep = f.mixed[~f.train]
    return keep, {arm: pred[keep] for arm, pred in fit(f, y).items()}


def external(code, source, selection, g, ops, decision):
    check(code in ("LUAD", "PAAD") and decision[2], "Require a supported source decision")
    reference, adaptive, _ = decision
    target = selection.cohort(g)
    keep, scores = target_predictions(source, target, g, ops)
    scores["reference"], scores["adaptive"] = scores[reference], scores[adaptive]
    y = target.y[target.burden > 0][keep]
    stats = paired(y, scores, int(code == "PAAD"))
    return dict(eligible=int(len(target.y)), mapped=int((target.burden > 0).sum()),
                evaluated=int(len(y)), reference=reference, adaptive=adaptive, **stats)
