"""V3.7 fixed-prediction site bootstrap, independent of arbitrary site names.

Every site contributes an integer pair count and a signed number of half-points
per comparison. All comparisons in a call use the same resampled sites. The
small-sample method includes every ordered draw with the correct multiplicity.
No site identifier or site-level input enters the returned metadata.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, prod

import numpy as np

from .. import check, rng

EXACT_LIMIT = 6
DRAWS = 10_000
# About two binomial standard errors of the rank at p=0.025 in 10,000 draws.
RANK_SHIFT = 32


@lru_cache(maxsize=EXACT_LIMIT)
def _multiplicities(n):
    """Cache combinatorial weights only, independent of any study records."""
    rows, frequencies = [], []
    for draw in combinations_with_replacement(range(n), n):
        counts = tuple(draw.count(i) for i in range(n))
        rows.append(counts)
        frequencies.append(factorial(n) // prod(factorial(k) for k in counts))
    check(sum(frequencies) == n**n, "Incomplete site resampling")
    return np.asarray(rows, dtype=np.int64), np.asarray(frequencies, dtype=np.int64)


def _draws(values, exact):
    n = len(values)
    if exact:
        weights, frequency = _multiplicities(n)
        return weights @ values, frequency

    gen = rng(10)
    p = np.full(n, 1 / n)
    # Bound the size of the temporary weight matrix for large cohorts.
    result = np.empty((DRAWS, values.shape[1]), dtype=np.int64)
    for start in range(0, DRAWS, 512):
        block = result[start:start + 512]
        block[:] = gen.multinomial(n, p, size=len(block)) @ values
    return result, np.ones(DRAWS, dtype=np.int64)


def _percentiles(num, denom, frequency, sensitivity):
    """Use linear percentile interpolation on the original ordered draws.

    Treat the count ratios and percentile positions as rational numbers. The
    float sort is only a first pass. Resolve any equal keys at a requested rank
    using the exact fractions, so close rational values cannot swap ranks.
    """
    values = num / denom
    order = np.argsort(values)
    sorted_values = values[order]
    cumulative = np.cumsum(frequency[order])
    last = int(cumulative[-1]) - 1

    def fraction(i):
        return Fraction(int(num[i]), int(denom[i]))

    def at(rank):
        index = cumulative.searchsorted(rank, side="right")
        value = sorted_values[index]
        start = sorted_values.searchsorted(value)
        end = sorted_values.searchsorted(value, side="right")
        # A constant or heavily tied contrast is common. Half-point counts
        # below this limit cross-multiply without overflowing int64.
        selected = order[start:end]
        first = selected[0]
        if end == start + 1:
            return fraction(first)
        if denom.max() <= 3_000_000_000 and np.all(
                num[selected] * denom[first] == num[first] * denom[selected]):
            return fraction(first)
        used = int(cumulative[start-1]) if start else 0
        for i in sorted(selected, key=fraction):
            used += int(frequency[i])
            if used > rank:
                return fraction(i)
        raise ValueError("Unexpected percentile rank")

    def percentile(k, offset=0):
        lower, rest = divmod(last * k, 40)
        lower += offset
        q = at(lower)
        return q + (at(lower + 1) - q) * Fraction(rest, 40) if rest else q

    low, high = percentile(1), percentile(39)
    limits = None
    if sensitivity:
        # A rank perturbation is a diagnostic, not another confidence interval.
        left, right = (percentile(1, k) for k in (-RANK_SHIFT, RANK_SHIFT))
        lower, upper = (percentile(39, k) for k in (-RANK_SHIFT, RANK_SHIFT))
        limits = dict(rank_offset=RANK_SHIFT, lower_limits=[str(left), str(right)],
                      widths=[str(lower - right), str(upper - left)])
    return low, high, limits


def site_intervals(counts, nets, *, legacy=False):
    """Return paired percentile limits and precision metadata for signed effects.

    The first entry in nets determines the primary contrast. A legacy plan
    retains its stipulated number of Monte Carlo draws at every site count.
    """
    counts = np.asarray(counts)
    check(counts.ndim == 1 and len(counts) >= 3 and counts.dtype.kind in "iu"
          and np.all(counts > 0) and len(nets), "Expected three or more scoring sites")
    n = len(counts)
    check(2 * int(counts.max()) * n <= 2**53, "Too many pairs for exact integer resampling")
    counts = counts.astype(np.int64, copy=False)
    columns = [counts]
    for net in nets.values():
        half = np.asarray(net, dtype=float) * 2
        check(half.shape == counts.shape and np.all(np.abs(half) <= 2 * counts)
              and np.all(half == np.rint(half)), "Expected signed ranking points by site")
        columns.append(half.astype(np.int64))

    # Canonicalise on pair counts then each contrast in protocol order.
    # Permutations inside an exact tie have no effect on any estimate.
    values = np.column_stack(columns)[np.lexsort(tuple(reversed(columns)))]
    exact = n <= EXACT_LIMIT and not legacy
    totals, frequencies = _draws(values, exact)
    denominator = 2 * totals[:, 0]
    info = dict(method="exact" if exact else "monte_carlo",
                draws=int(frequencies.sum()), percentile="linear",
                rank_sensitivity=None)
    intervals = {}
    for j, name in enumerate(nets, 1):
        low, high, limits = _percentiles(totals[:, j], denominator, frequencies,
                                          sensitivity=(j == 1 and not exact))
        intervals[name] = [float(low), float(high)]
        if j == 1:
            info.update(primary=name, lower=str(low), upper=str(high),
                        width=str(high-low), rank_sensitivity=limits)
    return intervals, info


def site_interval(counts, net):
    """Return the label-independent interval for one comparison."""
    return site_intervals(counts, {"effect": net})[0]["effect"]
