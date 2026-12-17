"""Fixed-score sensitivity checks for the recorded within-site comparisons."""

import numpy as np

from .. import check, rng
from ..metrics import pairs, wins

_DRAWS = 999
_CUTS = (5, 10, 20, 50)


def _scores(values, indices, shape):
    vector = np.asarray(values, dtype=float)
    check(vector.shape == shape and np.isfinite(vector[indices]).all(),
          "Invalid held-out scores")
    return vector[indices]


def _paired(y, sites, mixed):
    """Index distinct paired people once, regardless of their number of pairs."""
    check(y.ndim == 1 and sites.shape == mixed.shape == y.shape, "Invalid evaluation rows")
    a, b, group = pairs(y, sites, mixed)
    people = np.unique(np.r_[a, b])
    return people, np.searchsorted(people, a), np.searchsorted(people, b), group


def shuffle(y, sites, mixed, rare, full, shared, seed):
    """Reassign the graph contribution within paired site and rare-count blocks.

    The recipient keeps their own shared component. All differences use the
    same fit-only ranking as reference. With no eligible movement all 999
    draws are identical to the observed result.
    """
    people, a, b, _ = _paired(y, sites, mixed)
    count = _scores(rare, people, y.shape)
    check((count >= 1).all() and (count == np.floor(count)).all(), "Invalid rare counts")
    graph = _scores(full, people, y.shape)
    common = _scores(shared, people, y.shape)
    extra = graph - common
    base = wins(common[a] - common[b]).sum()
    actual = wins(graph[a] - graph[b]).sum()
    observed = float((actual - base) / len(a))

    gen = rng(32, seed)
    site = np.unique(sites[people], return_inverse=True)[1].ravel()
    block = site * (len(_CUTS) + 1) + np.digitize(count, _CUTS)
    original = np.arange(len(people))
    order = np.tile(original, (_DRAWS, 1))
    movable = 0
    for key in np.unique(block):
        idx = np.flatnonzero(block == key)
        if len(idx) > 1:
            movable += len(idx)
            order[:, idx] = gen.permuted(order[:, idx], axis=1)
    if not movable:
        return dict(movable=0, mean_moved=0.0, observed=observed, median=observed,
                    low=observed, high=observed, at_least=_DRAWS)

    check((block[order] == block).all() and (np.sort(order, axis=1) == original).all(),
          "Invalid reassignment")
    totals = np.empty(_DRAWS)
    for start in range(0, _DRAWS, 32):
        batch = order[start:start + 32]
        # Avoid subtracting and re-adding the same term on unchanged rows.
        score = np.where(batch == original, graph, common + extra[batch])
        totals[start:start + 32] = wins(score[:, a] - score[:, b]).sum(axis=1)
    lo, mid, hi = np.quantile((totals - base) / len(a), [0.025, 0.5, 0.975])
    return dict(movable=movable, mean_moved=float(np.count_nonzero(order != original) / _DRAWS),
                observed=observed, median=float(mid), low=float(lo), high=float(hi),
                at_least=int(np.count_nonzero(totals >= actual)))


def changes(y, sites, mixed, scores, contrasts, *, interval=None):
    """Keep historical draws for frozen tables. Local studies supply their interval rule."""
    people, a, b, group = _paired(y, sites, mixed)
    n = np.bincount(group)
    if interval is None:
        weights = rng(10).multinomial(len(n), np.ones(len(n)) / len(n), size=10000)
        denominator = weights @ n
    points = {}
    for arm, values in scores.items():
        v = _scores(values, people, y.shape)
        points[arm] = wins(v[a] - v[b])
    result = {}
    for name, (first, second) in contrasts.items():
        diff = points[first] - points[second]
        net = np.bincount(group, weights=diff, minlength=len(n))
        fixed = (np.quantile(weights @ net / denominator, [0.025, 0.975]).tolist()
                 if interval is None else interval(n, net))
        omit = (net.sum() - net) / (n.sum() - n)
        result[name] = dict(delta=float(diff.mean()), equal=float((net / n).mean()),
                            fixed=fixed,
                            omit=[float(omit.min()), float(omit.max())],
                            gained=float(np.maximum(diff, 0).sum()),
                            lost=float(np.maximum(-diff, 0).sum()))
    return result
