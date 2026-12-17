"""Post hoc fixed-model check for the diagonal of the squared similarity."""

import numpy as np

from .. import check
from ..diagnostics.folds import fold
from ..engine import ridge
from ..metrics import pairs, wins
from .transport import target_fold


def sharpen(g):
    q = g * g
    np.fill_diagonal(q, np.diag(g))
    return q


def predict(f, y):
    g = f.graph
    k = sharpen(g)
    changed = int((np.abs(np.diag(g)[f.train] - np.diag(g * g)[f.train]) > 1e-8).sum())
    return changed, ridge(f.anchor + k, y, f.train)


def score(y, values, a, b, affected):
    check(np.isfinite(values[a]).all() and np.isfinite(values[b]).all(), "Missing score")
    return dict(changed_training_rows=affected, pairs=len(a),
                points=float(wins(values[a] - values[b]).sum()))


def repeat(evs, targets, g, ops):
    results = {}
    for code, ev in evs.items():
        study = ev.study
        changed = 0
        values = np.full(len(study.y), np.nan)
        mixed = np.zeros(len(study.y), bool)
        for held in ev.held:
            f = fold(study, ops, [held])
            n, values[~f.train] = predict(f, study.y)
            changed += n
            mixed[~f.train] = f.mixed[~f.train]
        a, b, _ = pairs(ev.y, ev.sites, mixed[ev.target])
        results[code] = score(ev.y, values[ev.target], a, b, changed)
    for code in ("LUAD", "PAAD"):
        target = targets[code].cohort(g)
        f, masked = target_fold(evs[code].study.c, target, g, ops)
        n, values = predict(f, masked)
        keep = f.mixed[~f.train]
        y = target.y[target.burden > 0][keep]
        pos, neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
        results["CPTAC_" + code] = score(y, values[keep], np.repeat(pos, len(neg)),
                                         np.tile(neg, len(pos)), n)
    return results
