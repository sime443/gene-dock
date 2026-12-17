"""Repeat the ovarian comparison under one alternate record rule. No model tuning."""

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from .. import check
from ..adaptive.selection import fit
from ..cohort import Cohort, graph
from ..diagnostics.folds import fold
from ..metrics import pairs, wins
from ..robustness.policies import select
from ..series.analysis import number, operators
from ..studies.analysis import ProjectStudy
from . import MODELS, POLICIES, RUNS
from .intake import profiles, read, stage


def _hybrid(train, test, hold):
    """Replace the outer test site's profile and mapping losses, leaving all training rows intact."""
    x = sparse.vstack([test.x[i] if held else train.x[i] for i, held in enumerate(hold)],
                      format="csr")
    return Cohort(x, train.y, train.site, np.where(hold, test.loss, train.loss))


def _predict(training, test, ops, policies):
    """Fit once per fold. Reuse fixed scores when only selector decisions differ."""
    train = training.c
    keep = np.zeros(len(train.y), bool)
    scores = {run: {k: np.full(len(keep), np.nan) for k in MODELS} for run in policies}
    for site in training.sites:
        hold = train.site == site
        current = (training if train is test else
                   ProjectStudy(_hybrid(train, test, hold), training.g))
        f = fold(current, ops, [site])
        check(np.array_equal(f.train, ~hold), "Unexpected training fold")
        keep[hold] = f.mixed[hold]
        predictions = fit(f, current.y)
        for run, choices in policies.items():
            if keep[hold].any() and len(np.unique(train.y[hold & keep])) == 2:
                check(choices[site].supported, "Missing selection support for a scored site")
            for key in MODELS:
                arm = key if key == "anchor" else getattr(choices[site], key)
                scores[run][key][hold] = predictions[arm]
    check(all(np.isfinite(v).all() for r in scores.values() for v in r.values()),
          "Incomplete outer predictions")
    return keep, scores


def _largest(sites):
    codes, sizes = np.unique(sites, return_counts=True)
    leaders = codes[sizes == sizes.max()]
    check(len(leaders) == 1, "The original scoring sites have no unique largest site")
    return leaders[0]


def _scores(scores, pos, neg, large, dual):
    dual_pair = dual[pos] | dual[neg]
    result = {}
    for key, use in (("all", np.ones_like(large)), ("largest", large), ("others", ~large)):
        people = np.unique(np.r_[pos[use], neg[use]])
        n = int(use.sum())
        totals = {k: float(wins(v[pos[use]] - v[neg[use]]).sum()) for k, v in scores.items()}
        result[key] = dict(people=len(people), dual_people=int(dual[people].sum()),
                           pairs=n, pairs_with_dual=int(dual_pair[use].sum()), points=totals,
                           adaptive_minus_reference=number((totals["adaptive"]-totals["reference"])/n),
                           adaptive_minus_anchor=number((totals["adaptive"]-totals["anchor"])/n),
                           auroc={k: number(v/n) for k, v in totals.items()})
    return result


def _aligned(masks):
    common = np.logical_and.reduce(masks)
    changed = np.logical_or.reduce(masks) != common
    check(not changed.any(), "Profile eligibility changed. The common-pair comparison no longer applies.")
    return common


def compute(folder):
    original, alternative, dual, intake, stages = read(folder)
    with threadpool_limits(limits=1):
        g = graph()
        a, b, stats = profiles(original, alternative, dual, g)
        intake.update(stats)
        ops = operators(g)
        first, last = ProjectStudy(a, g), ProjectStudy(b, g)
        old, new = select(first, ops), select(last, ops)
        mask, scores = _predict(first, a, ops, {"original": old})
        held, test_scores = _predict(first, b, ops, {"held_out": old})
        both, replacements = _predict(last, b, ops, {"refitted": old, "reselected": new})
    # Identical site, outcome and membership arrays guarantee identical pair identities.
    mixed = _aligned([mask, held, both])
    pos, neg, groups = pairs(a.y, a.site, mixed)
    scored = np.unique(np.r_[pos, neg])
    sites = a.site[pos]
    largest = _largest(sites)
    common = dict(people=len(scored), pairs=len(pos), sites=len(np.unique(groups)),
                  changed_mixed_status=0)
    stages.update(mapped=stage(zip(a.site, a.y)), mixed=stage(zip(a.site[mixed], a.y[mixed])),
                  scored=stage(zip(a.site[scored], a.y[scored])))
    predictions = {**scores, **test_scores, **replacements}
    runs = {k: _scores(predictions[k], pos, neg, sites == largest, dual) for k in RUNS}
    changes = {}
    for key in POLICIES:
        changed = {s for s in np.unique(sites) if getattr(old[s], key) != getattr(new[s], key)}
        changes[key] = dict(sites=len(changed), largest=largest in changed)
    return dict(study="OV", allowed=original.flow["allowed"], stages=stages,
                intake=intake, runs=runs, common=common, choice_changes=changes)
