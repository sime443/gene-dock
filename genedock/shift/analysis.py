"""Frozen predictions first, descriptive population and site checks second."""

from dataclasses import dataclass

import numpy as np

from .. import check
from ..adaptive.analysis import outer
from ..adaptive.transport import target_predictions
from ..metrics import wins
from ..robustness import POLICIES
from ..robustness.policies import decide, select
from ..series.analysis import number
from . import ALL, BANDS, CLINICAL, COMPARISONS, METRICS
from .clinical import summarise
from .stats import association


def rounded(v):
    return None if v is None else number(v)


def _feature_masks(x, count):
    """Use the original 1% rule. Absent columns are rare, but never shared."""
    common = count * 100 >= x.shape[0]
    return common, (~common) & (count > 0)


def _hit(x, columns):
    return np.asarray(x[:, columns].getnnz(axis=1)).ravel() > 0


def representation(train, target):
    """Only the training rows determine which features are rare and shared."""
    check(train.shape[0] > 0 and target.shape[0] > 0 and train.shape[1] == target.shape[1],
          "Incompatible feature matrices")
    common, shared = _feature_masks(train, train.getnnz(axis=0))
    def mixed(x):
        return _hit(x, common) & _hit(x, ~common)
    # Keep the initial any-overlap screen and a separate half-overlap diagnostic.
    # Neither controls model fitting, eligibility or selection.
    rare_n = target[:, ~common].getnnz(axis=1)
    found = target[:, shared].getnnz(axis=1)
    fraction = np.divide(found, rare_n, out=np.zeros(len(found)), where=rare_n > 0)
    return mixed(train), mixed(target), fraction


@dataclass
class Population:
    cohort: object
    intake: dict | None

    def __post_init__(self):
        self.keys = []
        if self.intake is not None:
            self.keys = sorted(k for k,p in self.intake.items() if p.eligible)
            check(np.array_equal(np.bincount(self.cohort.site),
                                 [self.intake[k].eligible for k in self.keys]),
                  "Sites disagree with the clinical roster")

    def profile(self, mask, mixed, *, site=None, exclude=False):
        n = int(mask.sum())
        check(n == len(mixed) and n > 0, "Profile size mismatch")
        c = self.cohort
        if self.intake is None:
            data = dict(allowed=None, known=None, eligible=n, **dict.fromkeys(CLINICAL))
        else:
            data = summarise(part for k, part in self.intake.items()
                             if site is None or ((k == self.keys[site]) != exclude))
            check(data["eligible"] == n, "Study profile disagrees with eligibility")
        hits = c.burden[mask]
        lost = int(c.loss[mask].sum())
        total = int(hits.sum()) + lost
        data.update(positive=float(c.y[mask].mean()), median_hits=float(np.median(hits)),
                    unmapped=lost / total if total else None, mixed=float(mixed.mean()))
        return data


def _rounded_dict(raw):
    return {k:v if type(v) is int else rounded(v) for k,v in raw.items()}


def _compare(target, training):
    return {k:None if training[k] is None or target[k] is None else abs(target[k] - training[k])
            for k in METRICS}


def _sites(pop, source):
    """Use full eligible rows, including records with zero mapped hits."""
    c = pop.cohort
    shared = np.zeros(len(c.y), float)
    mixed = np.zeros(len(c.y), bool)
    ref = None
    comparisons = {}
    if source is not None:
        tr = source.cohort
        train_mixed, mixed, shared = representation(tr.x, c.x)
        ref = source.profile(np.ones(len(tr.y),bool), train_mixed)
    for s in np.unique(c.site):
        sub = c.site == s
        if source is None:
            train_mixed, mixed[sub], shared[sub] = representation(c.x[~sub], c.x[sub])
            baseline = pop.profile(~sub, train_mixed, site=s, exclude=True)
        else:
            baseline = ref
        current = pop.profile(sub, mixed[sub], site=s)
        comparisons[s] = (baseline, current, _compare(current, baseline))
    full = pop.profile(np.ones(len(c.y),bool), mixed)
    return (dict(target=_rounded_dict(full), source=_rounded_dict(ref) if ref else None),
            mixed, shared, comparisons)


def decomposition(left, right):
    """Split a rate difference symmetrically using the three overlap strata.

    Each sequence contains (pair count, net points) for the same ordered bands.
    A positive count on just one side makes that band's other rate unknowable.
    """
    check(len(left) == len(right) == len(BANDS), "Expected three overlap bands")
    total_l, total_r = (sum(n for n,_ in side) for side in (left,right))
    check(total_l > 0 and total_r > 0, "Need two groups for decomposition")
    mix = within = 0.0
    for (nl,dl),(nr,dr) in zip(left,right,strict=True):
        check(abs(dl) <= nl and abs(dr) <= nr, "Invalid ranking totals")
        if not (nl or nr):
            continue
        if not (nl and nr):
            return None, None
        wl, wr = nl/total_l, nr/total_r
        a, b = dl/nl, dr/nr
        mix += (wl-wr)*(a+b)/2
        within += (wl+wr)*(a-b)/2
    return number(mix), number(within)


def aggregate(pop, original_mixed, fixed, decisions, *, source=None, pooled=False, trace=None):
    """Account for every scored pair once. The only stored site data are private traces."""
    c = pop.cohort
    profiles, mixed, shared, site_profiles = _sites(pop, source)
    mapped = c.burden > 0
    check(np.array_equal(mixed[mapped],original_mixed), "Study eligibility differs from fitted folds")
    y, sites, use, overlap = c.y[mapped], c.site[mapped], mixed[mapped], shared[mapped]
    check(all(x.shape == y.shape and np.isfinite(x[use]).all() for x in fixed.values()),
          "Missing test score")
    rows, strata_by_site = [], []
    any_both = 0
    bands = {k:dict(pairs=0,points=dict.fromkeys(ALL,0.0)) for k in BANDS}
    for site in np.unique(sites):
        sub = use & (sites == site)
        pos, neg = np.flatnonzero(sub & (y==1)), np.flatnonzero(sub & (y==0))
        if not len(pos) or not len(neg):
            continue
        d = decisions[site] if source is None else decisions
        before, after, gaps = site_profiles[site]
        a, b = np.repeat(pos, len(neg)), np.tile(neg, len(pos))
        any_both += int(((overlap[a] > 0) & (overlap[b] > 0)).sum())
        count = (overlap[a] >= .5).astype(int) + (overlap[b] >= .5).astype(int)
        masks = {k:count == value for k,value in zip(BANDS,(2,1,0),strict=True)}
        for key, mask in masks.items():
            bands[key]["pairs"] += int(mask.sum())
        points = {}
        local = {k:dict(pairs=int(m.sum()),points={}) for k,m in masks.items()}
        for name in ALL:
            pred = fixed[getattr(d,name) if name in POLICIES else name]
            q = wins(pred[a]-pred[b])
            points[name] = float(q.sum())
            for key, mask in masks.items():
                local[key]["points"][name] = float(q[mask].sum())
                bands[key]["points"][name] += local[key]["points"][name]
        strata_by_site.append(local)
        effects = {name:(points[u]-points[v])/len(a) for name,(u,v) in COMPARISONS.items()}
        rows.append((len(a), int(sub.sum()), d.supported, gaps, effects))
        if trace is not None:
            record = dict(scoring_site=len(rows), pairs=len(a), people=int(sub.sum()),
                          supported=d.supported, adaptive=d.adaptive, reference=d.reference)
            for k in METRICS:
                record["train_"+k] = rounded(before[k])
                record["test_"+k] = rounded(after[k])
                record["gap_"+k] = rounded(gaps[k])
            # Private diagnostics use exact totals, never reconstruct half-points from rounded effects.
            record.update({f"net_{k}": points[u] - points[v] for k,(u,v) in COMPARISONS.items()})
            record.update({f"{k}_pairs": local[k]["pairs"] for k in BANDS})
            record.update(_rounded_dict(effects))
            trace.append(record)
    check((len(rows)==1 if pooled else len(rows)>=3), "Incorrect informative site count")
    totals = [r[0] for r in rows]
    n = sum(totals)
    main = totals.index(max(totals))
    supported = sum(r[0] for r in rows if r[2])
    status = ("source_selection" if pooled else "supported" if supported == n else
              "partial_fallback" if supported else "fallback_only")
    contrasts, associations = {}, {}
    for name,(u,v) in COMPARISONS.items():
        net = sum(s["points"][u] - s["points"][v] for s in bands.values())
        values = [r[4][name] for r in rows]
        check(abs(net - sum(t*x for t,x in zip(totals,values,strict=True))) < 1e-6,
              "Pair accounting mismatch")
        desc = dict(delta=number(net/n),equal=None,largest=None,rest=None,low=None,high=None,
                    composition=None,within=None)
        if not pooled:
            drop = [(net-t*x)/(n-t) for t,x in zip(totals,values,strict=True)]
            desc.update(equal=number(sum(values)/len(values)),largest=number(values[main]),
                        rest=number(drop[main]),low=number(min(drop)),high=number(max(drop)))
            left, right = [], []
            for key, full in bands.items():
                top = strata_by_site[main][key]
                diff = top["points"][u] - top["points"][v]
                left.append((top["pairs"], diff))
                right.append((full["pairs"]-top["pairs"], full["points"][u]-full["points"][v]-diff))
            desc["composition"], desc["within"] = decomposition(left, right)
            associations[name] = {k:association([r[3][k] for r in rows],values) for k in METRICS}
        contrasts[name] = desc
    return dict(pairs=n,people=sum(r[1] for r in rows),sites=None if pooled else len(rows),
                status=status, largest_pairs=None if pooled else totals[main], supported_pairs=supported,
                any_shared_pairs=any_both, profiles=profiles, strata=bands, contrasts=contrasts, associations=associations)


def internal(ev, ops, pop, *, trace=None):
    mixed, scores, _ = outer(ev, ops)
    choices = select(ev.study, ops)
    onward = decide(ev.y, ev.sites, mixed, scores)
    return aggregate(pop, mixed, scores, choices, trace=trace), onward


def transfer(source, target, g, ops, decision, *, pooled):
    check(decision.supported, "Missing source decision")
    keep, subset = target_predictions(source.cohort, target.cohort, g, ops)
    scores = {}
    for name, values in subset.items():
        scores[name] = np.full(len(keep),np.nan)
        scores[name][keep] = values
    return aggregate(target, keep, scores, decision, source=source, pooled=pooled)
