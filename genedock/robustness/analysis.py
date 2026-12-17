"""Score choices on unseen outer sites. Retain no individual scores or site identifiers."""

import numpy as np

from .. import check
from ..adaptive import ARMS, REFERENCE
from ..adaptive.analysis import outer
from ..adaptive.results import selection_status
from ..adaptive.transport import paired, target_predictions
from ..benchmark import independent_points
from ..diagnostics.analysis import _round
from ..diagnostics.stability import changes
from ..metrics import pairs, wins
from ..series.analysis import number
from . import ALL, CONTRASTS, POLICIES
from .policies import decide, select


def _summarise(decisions, counts, points):
    switches = {}
    for policy in POLICIES:
        changed = [k for k, d in decisions.items() if getattr(d, policy) != d.adaptive]
        switches[policy] = dict(
            decisions_changed=len(changed), pairs_changed=sum(counts[k] for k in changed),
            network_pairs=sum(counts[k] for k, d in decisions.items() if getattr(d, policy) not in REFERENCE),
            baseline_pairs=sum(counts[k] for k, d in decisions.items() if getattr(d, policy) == "anchor"))
    # Retain descriptions of the training signal in the same units as the test gain.
    # Each group contains whole decisions. A source-only transfer has one decision.
    diag = {}
    for role, margin in (("anchor", "baseline_margin"), ("reference", "reference_margin")):
        tested = [k for k, d in decisions.items()
                  if counts[k] and d.supported and d.adaptive != ("anchor" if role == "anchor" else d.reference)]
        covered = sum(counts[k] for k in tested)
        gaps = [points[k]["adaptive"] - points[k][role] for k in tested]
        mean = sum(counts[k] * getattr(decisions[k], margin)[0] for k in tested)
        diag[role] = dict(tested_decisions=len(tested), tested_pairs=covered,
                          inner_delta=number(mean / covered) if covered else None,
                          outer_delta=number(sum(gaps) / covered) if covered else None,
                          better=sum(int(x > 0) for x in gaps), worse=sum(int(x < 0) for x in gaps),
                          even=sum(int(x == 0) for x in gaps))
    return switches, diag


def _source(decision):
    return {k: getattr(decision, k) for k in POLICIES}


def _trace(index, d, count, points):
    """Private local file only. Indices are evaluation order, never centre codes."""
    row = dict(split=index, supported=d.supported, inner_sites=d.inner_sites,
               inner_pairs=d.inner_pairs, test_pairs=count, **_source(d))
    for label, data in (("anchor", d.baseline_margin), ("reference", d.reference_margin)):
        for suffix, value in zip(("pairs", "equal", "min_pairs", "min_equal"), data or (None,)*4, strict=True):
            row[f"inner_vs_{label}_{suffix}"] = None if value is None else number(value)
    for name in ALL:
        row[f"points_{name}"] = points[name] if count else None
    return row


def evaluate(ev, ops, *, transfer=None, trace=None):
    """Make one decision per outer split, or reuse a decision locked on the source."""
    mixed, fixed, _ = outer(ev, ops)
    if transfer is None:
        decisions = select(ev.study, ops)
        onward = decide(ev.y, ev.sites, mixed, fixed)
    else:
        check(len(ev.held) == 1 and transfer.supported, "Require one supported source decision")
        decisions, onward = {ev.held[0]: transfer}, None
    splits = ev.study.s[ev.target]
    check(set(ev.held) == set(decisions) == set(splits), "Unexpected site assignments")
    a, b, group = pairs(ev.y, ev.sites, mixed)
    check(np.array_equal(splits[a], splits[b]), "Pairs cross held-out splits")
    scores = dict(fixed)
    for policy in POLICIES:
        chosen = np.full(len(ev.y), np.nan)
        for key, d in decisions.items():
            take = splits == key
            chosen[take] = fixed[getattr(d, policy)][take]
        scores[policy] = chosen
    n = np.bincount(group)
    largest = group == np.argmax(n)
    counts = {k: int((splits[a] == k).sum()) for k in decisions}
    by_split = {k: {} for k in decisions}
    models = {}
    for name in ALL:
        pred = scores[name]
        check(np.isfinite(pred).all(), "Missing outer values")
        values = wins(pred[a] - pred[b])
        total, size = independent_points(ev.y[mixed], ev.sites[mixed], pred[mixed])
        check(total == values.sum() and size == len(a), "Independent ranking check failed")
        models[name] = dict(points=float(total), auc=number(total / len(a)),
                            largest=float(values[largest].sum()))
        for k in decisions:
            by_split[k][name] = float(values[splits[a] == k].sum())
    if trace is not None:
        trace.extend(_trace(i, d, counts[k], by_split[k])
                     for i, (k, d) in enumerate(decisions.items(), 1))
    switches, diagnostics = _summarise(decisions, counts, by_split)
    supported = sum(counts[k] for k, d in decisions.items() if d.supported)
    status = selection_status(dict(pairs=len(a), supported_pairs=supported))
    result = dict(status=status, pairs=len(a), people=len(np.unique(np.r_[a,b])),
                  sites=len(n), largest_pairs=int(n.max()), supported_pairs=supported,
                  decisions=len(decisions), models=models,
                  differences=_round(changes(ev.y, ev.sites, mixed, scores, CONTRASTS)),
                  choices=switches, diagnostics=diagnostics,
                  source=_source(transfer) if transfer else None)
    return result, onward


def external(code, source, target, g, ops, decision):
    check(code in ("LUAD", "PAAD") and decision.supported, "Missing source decision")
    keep, scores = target_predictions(source, target, g, ops)
    chosen = _source(decision)
    scores.update({k: scores[v] for k, v in chosen.items()})
    y = target.y[target.burden > 0][keep]
    stats = paired(y, scores, int(code == "PAAD"), contrasts=CONTRASTS)
    n = stats["pairs"]
    for row in stats["models"].values():
        row["largest"] = None
    for row in stats["differences"].values():
        row.update(equal=None, omit=None)
    pts = {name: row["points"] for name, row in stats["models"].items()}
    switches, diagnostics = _summarise({0: decision}, {0: n}, {0: pts})
    return dict(status="source_selection", pairs=n, people=len(y), sites=None, largest_pairs=None,
                supported_pairs=n, decisions=1, models=stats["models"],
                differences=stats["differences"], choices=switches,
                diagnostics=diagnostics, source=chosen)
