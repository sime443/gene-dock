"""Conditionally reassign only held-out rare score contributions. Fixed fits, no retraining."""

import numpy as np

from . import check, rng
from .metrics import pairs
from .metrics import wins


def exchange(keys, ix, n, stream):
    check(
        keys.ndim == 2 and keys.shape[0] == len(ix) and ix.dtype == bool and n > 0,
        'invalid shuffle',
    )
    ids = np.flatnonzero(ix)
    order = np.tile(np.arange(len(ix)), (n, 1))
    group = np.unique(keys[ids], axis=0, return_inverse=True)[1].ravel()
    gen = rng(20, stream)
    movable = 0
    blocks = 0
    # Shuffle within each block while leaving all rows outside the mask fixed.
    for i in np.unique(group):
        slot = ids[group == i]
        if len(slot) > 1:
            movable += len(slot)
            blocks += 1
            order[:, slot] = gen.permuted(order[:, slot], axis=1)
    check(
        movable > 0
        and np.array_equal(
            group[np.searchsorted(ids, order[:, ids])],
            np.broadcast_to(group, (n, len(ids))),
        ),
        'invalid block movement',
    )
    check((np.sort(order[:, ids], axis=1) == ids).all(), 'not a permutation')
    return order, dict(
        movable=movable,
        variable_blocks=blocks,
        average_moved=float(np.mean((order != np.arange(len(ix))).sum(1))),
    )


def reassign(y, s, ix, anchor, pred, parts, keys, n, stream):
    a, b, _ = pairs(y, s, ix)
    base = wins(anchor[a] - anchor[b]).sum()
    order, meta = exchange(keys, ix, n, stream)
    result = {}
    for k in ('direct', 'graph'):
        q = parts[k]
        p = pred[k]
        original = wins(p[a] - p[b]).sum() - base
        no_rare = p - q
        omitted = wins(no_rare[a] - no_rare[b]).sum() - base
        tally = []
        for start in range(0, n, 20):
            scrambled = no_rare + q[order[start:start + 20]]
            tally.extend(wins(scrambled[:, a] - scrambled[:, b]).sum(axis=1) - base)
        tally = np.asarray(tally)
        ge = (tally >= original).sum()
        result[k] = dict(
            draws=n,
            points=original,
            omitted_points=omitted,
            delta=original / len(a),
            median_points=np.median(tally),
            mean_points=np.mean(tally),
            shuffled_95=np.quantile(tally / len(a), [0.025, 0.975]),
            matching_or_better=ge,
            ties=(tally == original).sum(),
            add_one=(ge + 1) / (1 + n),
        )
    return dict(**meta, pairs=len(a), arms=result)


def controls(study, pred, counts, coef):
    y, s = (study.y, study.s)
    mixed = study.mixed[10]
    check(np.all(counts[0, mixed] >= 1), 'no rare hit')
    band = np.digitize(counts[0], [10, 30, 60, 100])
    out = {}
    for j, (name, keys) in enumerate([
        ('exact_rare_count', (s, counts[0])),
        ('tp53_and_rare_band', (s, study.tp, band)),
    ]):
        out[name] = reassign(y, s, mixed, pred['anchor'], pred, coef, np.column_stack(keys), 999, j)
    return out
