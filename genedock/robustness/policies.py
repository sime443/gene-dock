"""Test two pre-set fallbacks using inner predictions only."""

from dataclasses import dataclass
from fractions import Fraction

import numpy as np

from ..adaptive.selection import choose, nested
from ..metrics import pairs, wins


@dataclass(frozen=True)
class Decision:
    reference: str
    adaptive: str
    guarded: str
    restricted: str
    supported: bool
    inner_sites: int
    inner_pairs: int
    # Pair, equal-site and minimum leave-one-out margins in each weighting.
    baseline_margin: tuple
    reference_margin: tuple


UNSUPPORTED = Decision(*(["anchor"] * 4), False, 0, 0, (), ())


def margins(n, net_twice):
    """Use exact half-points. Drop one validation site's votes, never its training rows."""
    total, pairs_n = sum(net_twice), sum(n)
    rates = [Fraction(x, 2 * k) for x, k in zip(net_twice, n, strict=True)]
    return (Fraction(total, 2 * pairs_n), sum(rates) / len(n),
            min(Fraction(total - x, 2 * (pairs_n - k)) for x, k in zip(net_twice, n, strict=True)),
            (sum(rates) - max(rates)) / (len(n) - 1))


def decide(y, sites, mask, scores):
    ref, adaptive, supported = choose(y, sites, mask, scores)
    if not supported:
        return UNSUPPORTED
    a, b, group = pairs(y, sites, mask)
    n = np.bincount(group).tolist()

    def points(name):
        v = scores[name]
        return np.bincount(group, weights=2 * wins(v[a] - v[b])).astype(int)

    selected = points(adaptive)
    base_gap = margins(n, (selected - points("anchor")).tolist())
    ref_gap = margins(n, (selected - points(ref)).tolist())
    return Decision(ref, adaptive,
                    adaptive if min(base_gap) > 0 else "anchor",
                    adaptive if min(ref_gap) > 0 else ref,
                    True, len(n), len(group), tuple(map(float, base_gap)), tuple(map(float, ref_gap)))


def select(study, ops):
    return nested(study, ops, selector=decide, fallback=UNSUPPORTED)
