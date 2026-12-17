"""Descriptive associations across equally weighted scoring sites."""

from math import isfinite
from numbers import Real
from statistics import correlation

from .. import check


def _rounded(value, *, gap):
    if value is None:
        return None
    check(isinstance(value, Real) and not isinstance(value, bool), "Expected a numeric site measure")
    try:
        finite = isfinite(value)
    except OverflowError:
        finite = False
    check(finite and (value >= 0 if gap else -1 <= value <= 1), "Invalid site measure")
    return round(float(value), 10)


def _rho(rows):
    x, y = zip(*rows)
    if len(set(x)) == 1 or len(set(y)) == 1:
        return None
    # CPython 3.12 assigns tied values their average rank within this subset.
    return round(correlation(x, y, method="ranked"), 7) or 0.0


def association(gaps, effects):
    """Compare absolute gaps with signed AUROC differences across complete sites.

    The full estimate needs five sites. Each omission reranks at least four
    remaining sites. The range includes only defined omission estimates.
    """
    rows = []
    for gap, effect in zip(gaps, effects, strict=True):
        x = _rounded(gap, gap=True)
        y = _rounded(effect, gap=False)
        if x is not None and y is not None:
            rows.append((x, y))
    n = len(rows)
    rho = _rho(rows) if n >= 5 else None
    omitted = []
    if rho is not None:
        for i in range(n):
            value = _rho(rows[:i] + rows[i+1:])
            if value is not None:
                omitted.append(value)
    return dict(n=n, rho=rho, low=min(omitted, default=None),
                high=max(omitted, default=None), omissions=len(omitted))
