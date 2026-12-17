"""Matched ranking diagnostics for the six comparisons in the frozen series."""

import numpy as np
from threadpoolctl import threadpool_limits

from .. import ARMS as ORIGINAL, check, load
from ..benchmark import augmented, independent_points
from ..cohort import graph
from ..engine import columns, ridge
from ..metrics import pairs
from ..network import kernel
from ..series.analysis import number, operators
from ..series.results import OUT as PREVIOUS, verify as verify_previous
from . import ARMS, CODES, COMPARISONS, design
from .folds import fold, prepare, project
from .refits import estimates, report
from .stability import changes, shuffle


def _diagonal(k):
    return np.diag(np.diag(k))


def _trimmed(train, burden):
    """Remove one row only from the solve. Freeze all transformations and test rows."""
    revised = train.copy()
    ix = np.flatnonzero(train)
    revised[ix[np.argmax(burden[ix])]] = False
    return revised


def predict(study, ops, held):
    f = fold(study, ops, [held])
    t, a, p, g = f.train, f.anchor, f.path, f.graph
    test = ~t
    e = kernel(f.rare)
    empty = np.diag(p) == 0
    direct = .5 * (e + p + e * (empty[:, None] & empty))
    seen = columns(f.rare, ~f.absent)
    check((seen[t] != f.rare[t]).nnz == 0, "Training features changed")
    known = .5 * (project(seen, ops[0]) + project(seen, ops[1]))
    check(np.allclose(known[np.ix_(t, t)], g[np.ix_(t, t)], rtol=0, atol=1e-12),
          "Training kernel changed")
    terms = dict(anchor=0, direct=direct, diagonal=_diagonal(direct),
                 raw_blend=.5 * (e + p), genes=e, path=p, path_diag=_diagonal(p),
                 graph=g, graph_diag=_diagonal(g), physical=f.physical,
                 dependency=f.dependency, hybrid=.5 * (e + g),
                 quarter=.25 * g, half=.5 * g, seen=known)
    scores = {}
    for arm, term in terms.items():
        k = a + term
        if arm == "graph":
            scores[arm], added = ridge(k, study.y, t, parts=(a, term))
            scores["fit_only"] = scores[arm] - added
        else:
            scores[arm] = ridge(k, study.y, t)
        if arm in ("graph", "path", "anchor", "direct"):
            check(np.allclose(scores[arm], augmented(k, study.y, t), rtol=0, atol=1e-10),
                  "Independent solver mismatch")
    reduced = _trimmed(t, study.burden)
    for arm in ("anchor", "path", "graph"):
        values = ridge(a + terms[arm], study.y, reduced)
        scores["trim_" + arm] = values[test[~reduced]]
    check(set(scores) == set(ARMS), "Missing diagnostic arm")

    # Coverage is summarised once per distinct paired person, with no training labels.
    rare = f.rare.getnnz(1)[test]
    unseen = rare - seen.getnnz(1)[test]
    contact = lambda k: (k[np.ix_(test, t)] > 1e-12).mean(axis=1)
    metrics = dict(rare=rare, novelty=unseen / np.maximum(1, rare),
                   exact_any=contact(e) > 0, path_any=~empty[test],
                   physical_any=np.diag(f.physical)[test] > 0,
                   dependency_any=np.diag(f.dependency)[test] > 0,
                   diagonal_changed=np.abs(np.diag(g - direct)[test]) > 1e-10,
                   exact_contact=contact(e), path_contact=contact(p), graph_contact=contact(g),
                   top_share=np.full(len(rare), study.burden[t].max() / study.burden[t].sum()))
    return test, f.mixed[test], scores, metrics


def collect(ev, ops):
    study = ev.study
    scores = {k: np.full(len(study.y), np.nan) for k in ARMS}
    counts, mixed = np.zeros(len(study.y), int), np.zeros(len(study.y), bool)
    measures = {}
    for held in ev.held:
        test, use, pred, fields = predict(study, ops, held)
        counts[test] += 1
        mixed[test] = use
        for k, value in pred.items():
            scores[k][test] = value
        for k, value in fields.items():
            measures.setdefault(k, np.full(len(test), np.nan))[test] = value
    check(np.array_equal(counts, ev.target.astype(int)), "Invalid split coverage")
    for values in (*scores.values(), *measures.values()):
        check(np.isfinite(values[ev.target]).all(), "Incomplete diagnostic coverage")
    return (mixed[ev.target], {k: x[ev.target] for k, x in scores.items()},
            {k: x[ev.target] for k, x in measures.items()})


def _round(v):
    if isinstance(v, dict):
        return {k: _round(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_round(x) for x in v]
    return v if type(v) is int or v is None else number(v)


def describe(code, ev, ops, reference):
    y, s = ev.y, ev.sites
    mixed, scores, fields = collect(ev, ops)
    a, b, which = pairs(y, s, mixed)
    people = np.unique(np.r_[a, b])
    support = reference["sample"]
    check((int(mixed.sum()), len(people), len(a), len(np.unique(which))) ==
          (support["people"], support["paired_people"], support["pairs"], support["informative_sites"]),
          "Evaluation population drift")
    models = {}
    for k, values in scores.items():
        pts, total = independent_points(y[mixed], s[mixed], values[mixed])
        check(total == len(a), "Pair count changed")
        if k in ORIGINAL:
            check(pts == reference["models"][k]["points"], "Original rankings did not reproduce")
        models[k] = dict(points=pts, auc=pts / total)
    deltas = changes(y, s, mixed, scores, COMPARISONS)
    control = shuffle(y, s, mixed, fields["rare"], scores["graph"], scores["fit_only"],
                      CODES.index(code))
    coverage = {k: float(np.mean(v[people])) for k, v in fields.items()}
    result = dict(models=models, differences=deltas, coverage=coverage, shuffle=control)
    return _round(result)


def finish(entry, values, reference):
    n = reference["flow"]["sites"]
    sample = reference["result"]["sample"]
    check((None if values is None else len(values)) == reference["result"]["valid_deletions"],
          "Deletion support changed")
    m = entry["models"]
    observed = (m["graph"]["points"] - m["path"]["points"]) / sample["pairs"]
    return dict(**entry, refit=report(values, n, observed))


def run(folder):
    design()
    verify_previous()
    original = load(PREVIOUS / "summary.json")
    result = {}
    with threadpool_limits(limits=1):
        g = graph()
        ops = operators(g)
        for code in CODES:
            print("Checking", code, flush=True)
            ev = prepare(code, folder, g)
            entry = describe(code, ev, ops, original[code]["result"])
            values = None if code == "COAD_READ" else estimates(ev.study, ops)
            result[code] = finish(entry, values, original[code])
    return result
