"""Count support for the exact local selection folds without fitting or scoring."""

from itertools import combinations

import numpy as np

from ..adaptive.results import selection_status, validate_support
from ..engine import frequency


_REASONS = {
    "small": "An inner training set has at most 100 people. A single hit then reaches 1% so no observed gene is rare.",
    "class": "An inner training set lacks one outcome among mapped profiles.",
    "common": "An inner training set has no observed common genes.",
    "rare": "An inner training set has no observed rare genes under the 1% rule.",
    "sites": "Fewer than three inner sites have opposite-label pairs among mixed profiles.",
    "people": "Fewer than ten distinct people contribute inner pairs in at least one outcome group.",
}


def _rows(study):
    return [np.flatnonzero(study.s == site) for site in study.sites]


def _pair_counts(study, rows):
    counts = []
    for ix in rows:
        keep = ix[study.mixed[10][ix]]
        n0, n1 = np.bincount(study.y[keep], minlength=2)
        counts.append(int(n0) * int(n1))
    return counts


def fixed_summary(study):
    """The caller has already checked the mapped outer folds in prepare()."""
    counts = _pair_counts(study, _rows(study))
    return f"Fixed models ready for {sum(counts)} pairs at {sum(n > 0 for n in counts)} scoring sites."


def cohort_summary(study, meta):
    """Surface attrition before a run without printing site keys or outcome labels."""
    from .local_report import site_flow

    flow = site_flow(study, meta)

    def total(key):
        return sum(row[key] for row in flow)

    text = (f"People entered {total('eligible')}, mapped {total('mapped')}, "
            f"mixed {total('mixed')}, scoring {total('paired_people')}.")
    if total("eligible") != total("paired_people"):
        text += (f"\nScoring excluded {total('no_hits')} without supplied hits, "
                 f"{total('unmapped_only')} with no mapped hits, "
                 f"{total('not_mixed')} missing a hit type, "
                 f"{total('no_partner')} without an opposite label at their site.")
    return text


def forecast(study):
    """Mirror nested() on a prepared local study, omitting both sites per inner fold.

    Count each scoring site and person once for every outer decision. No prediction
    arrays, kernel matrices or individual output rows are needed. Sites with no
    mapped profiles still contribute to eligible training frequency denominators.
    """
    rows = _rows(study)
    counts = _pair_counts(study, rows)
    sites = study.sites
    size = len(sites)
    blocked = [set() for _ in sites]
    inner_sites = np.zeros(size, dtype=int)
    inner_people = np.zeros((size, 2), dtype=int)
    minimum = len(study.c.y)
    for i, j in combinations(range(size), 2):
        omit = [sites[i], sites[j]]
        eligible = int((~np.isin(study.c.site, omit)).sum())
        minimum = min(minimum, eligible)
        train = ~np.isin(study.s, omit)
        problems = set()
        if set(study.y[train]) != {0, 1}:
            problems.add("class")
        common, absent = frequency(study.c.x, study.c.site, omit, 10)
        if not common.any():
            problems.add("common")
        if not (~common & ~absent).any():
            problems.add("small" if eligible <= 100 else "rare")
        if problems:
            blocked[i].update(problems)
            blocked[j].update(problems)
            continue
        for outer, inner in ((i, j), (j, i)):
            if blocked[outer]:
                continue
            ix = rows[inner]
            # The profile matrix is binary. Absent-in-training genes count
            # as rare on the held-out site, exactly as in diagnostics.fold.
            hits = study.x[ix] @ common.astype(np.int64)
            mixed = (hits > 0) & (hits < study.burden[ix])
            group = np.bincount(study.y[ix[mixed]], minlength=2)
            if group.min() > 0:
                inner_sites[outer] += 1
                inner_people[outer] += group
    for i, problems in enumerate(blocked):
        if problems:
            continue
        if inner_sites[i] < 3:
            problems.add("sites")
        if inner_people[i].min() < 10:
            problems.add("people")

    pairs = [n for n, issues in zip(counts, blocked, strict=True) if not issues]
    support = dict(splits=size, supported_splits=len(pairs),
                   informative=sum(n > 0 for n in counts),
                   supported_informative=sum(n > 0 for n in pairs),
                   pairs=sum(counts), supported_pairs=sum(pairs))
    validate_support(support)
    # Reasons concern failed scoring sites only. Several may apply to one site.
    reasons = [reason for reason in _REASONS if any(
        n and reason in issues for n, issues in zip(counts, blocked, strict=True))]
    return dict(**support, status=selection_status(support), reasons=reasons, min_train=minimum)


def _selection(report, methods):
    n, total = report["supported_pairs"], report["pairs"]
    sites, all_sites = report["supported_informative"], report["informative"]
    lines = [f"{methods} selection support {n}/{total} pairs at {sites}/{all_sites} scoring sites "
             f"({report['status']})."]
    if report["status"] == "fallback_only":
        lines.append("Warning. Selection unavailable. Every pair would use baseline fallback. "
                     "Interpret fixed comparisons only.")
    elif report["status"] == "partial_fallback":
        lines.append(f"Warning. {total-n} pairs would use baseline fallback. "
                     "Read the combined result as a mixture of selection and fallback.")
    if report["reasons"]:
        lines.extend(_REASONS[k] for k in report["reasons"])
        lines.append("Review site coverage and eligibility. Keep genuine sites and labels unchanged.")
    return lines


def describe(report, method="all"):
    """Display the supported routes for a private feasibility check."""
    title = {"all": "Adaptive, robustness and shift", "adaptive": "Adaptive",
             "robustness": "Robustness", "shift": "Shift"}[method]
    return "\n".join([
        f"Fixed models ready for {report['pairs']} pairs at {report['informative']} scoring sites.",
        f"Smallest inner training set has {report['min_train']} eligible people.",
        *_selection(report, title),
    ])


def warn(report):
    """Warn before a costly real run even when the separate check was skipped."""
    if report["status"] != "supported":
        print("\n".join(_selection(report, "Local")), flush=True)
