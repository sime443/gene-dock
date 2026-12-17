"""Evaluate selected models on untouched sites and a separate transfer target."""


import numpy as np

from .. import check, load
from ..benchmark import independent_points
from ..diagnostics import OUT as DIAGNOSTICS
from ..diagnostics.analysis import _round
from ..diagnostics.folds import fold
from ..diagnostics.stability import changes
from ..metrics import pairs
from ..series.results import OUT as SERIES
from . import ARMS, POLICIES, COMPARISONS
from .selection import choose, fit, nested


def effective(weights):
    """Inverse concentration of the nonnegative test-to-training similarities."""
    den = np.square(weights).sum(axis=1)
    num = np.square(weights.sum(axis=1))
    return np.divide(num, den, out=np.zeros_like(den, dtype=float), where=den > 0)


def outer(ev, ops):
    """All fixed candidates use the original held-out splits and the same pairs."""
    study = ev.study
    scores = {arm: np.full(len(study.s), np.nan) for arm in ARMS}
    reach = np.zeros((len(study.s), 2))
    use, seen = np.zeros(len(study.s), bool), np.zeros(len(study.s), int)
    for site in ev.held:
        f = fold(study, ops, [site])
        test = ~f.train
        seen[test] += 1
        use[test] = f.mixed[test]
        for arm, pred in fit(f, study.y).items():
            scores[arm][test] = pred
        w = f.graph[np.ix_(test, f.train)]
        reach[test] = np.column_stack([effective(w), effective(w * w)])
    check(np.array_equal(seen, ev.target.astype(int)) and
          all(np.isfinite(x[ev.target]).all() for x in scores.values()), "Missing outer prediction")
    return use[ev.target], {k: v[ev.target] for k, v in scores.items()}, reach[ev.target]


def attach(ev, fixed, mixed, choices):
    """Count all decisions and the pairs actually affected, including fallback."""
    splits = ev.study.s[ev.target]
    a, b, group = pairs(ev.y, ev.sites, mixed)
    check(np.array_equal(splits[a], splits[b]), "Pair crosses training splits")
    check(set(choices) == set(ev.held), "Unexpected policy decisions")
    predictions = dict(fixed)
    selected = {}
    for i, key in enumerate(POLICIES):
        values = np.full(len(ev.y), np.nan)
        counts = {arm: dict(splits=0, pairs=0) for arm in (*ARMS, "fallback")}
        for held in ev.held:
            choice = choices[held]
            arm = choice[i]
            label = arm if choice[2] else "fallback"
            take = splits == held
            values[take] = fixed[arm][take]
            counts[label]["splits"] += 1
            counts[label]["pairs"] += int((splits[a] == held).sum())
        check(np.isfinite(values).all(), "Incomplete policy predictions")
        predictions[key] = values
        selected[key] = counts
    eligible = np.array([choices[site][2] for site in splits[a]])
    coverage = dict(splits=len(ev.held), supported_splits=sum(int(x[2]) for x in choices.values()),
                    informative=len(np.unique(group)), supported_informative=len(np.unique(group[eligible])),
                    pairs=len(a), supported_pairs=int(eligible.sum()))
    return predictions, selected, coverage, np.unique(np.r_[a, b])


def evaluate(code, ev, ops, choices=None, transfer=None):
    mixed, fixed, reach = outer(ev, ops)
    if code == "COAD_READ":
        check(transfer is not None and choices is None, "Require a source-only choice")
        choices = {ev.held[0]: transfer}
        source = None
    else:
        # Used only for future datasets. For an internal site, the menu
        # choice instead excludes that site during all inner validations.
        source = choose(ev.y, ev.sites, mixed, fixed)
        if choices is None:
            choices = nested(ev.study, ops)
    scores, selected, coverage, people = attach(ev, fixed, mixed, choices)
    old = load(DIAGNOSTICS / "summary.json")[code]["models"]
    base = load(SERIES / "summary.json")[code]["result"]["sample"]
    check(len(people) == base["paired_people"] and coverage["pairs"] == base["pairs"]
          and int(mixed.sum()) == base["people"], "Evaluation population changed")
    models = {}
    for arm, p in scores.items():
        pts, n = independent_points(ev.y[mixed], ev.sites[mixed], p[mixed])
        check(n == coverage["pairs"], "Inconsistent evaluation pairs")
        if arm in old:
            check(pts == old[arm]["points"], "Original arm drift")
        models[arm] = dict(points=pts, auc=pts/n)
    delta = changes(ev.y, ev.sites, mixed, scores, COMPARISONS)
    check((reach[people, 1] <= reach[people, 0] + 1e-8).all(), "Similarity concentration mismatch")
    eff = dict(zip(("graph", "squared"), np.median(reach[people], axis=0), strict=True))
    return _round(dict(models=models, differences=delta, choices=selected, support=coverage,
                       effective=eff)), source
