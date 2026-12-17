"""Pair scores with site-aware uncertainty. Only the reporting module selects fields for export."""

import numpy as np
from scipy.stats import t
from sklearn.metrics import average_precision_score

from . import check, rng, CONTRASTS


def wins(diff):
    return (diff > 1e-12).astype(float) + 0.5 * (np.abs(diff) <= 1e-12)


def pairs(y, s, mask, match=None):
    check(y.shape == s.shape == mask.shape and mask.dtype == bool, 'alignment')
    check(set(np.unique(y[mask])) <= {0, 1} and mask.any(), 'invalid labels')
    lhs = []
    rhs = []
    group = []
    for site in np.unique(s[mask]):
        u = mask & (s == site)
        a = np.flatnonzero(u & (y == 1))
        b = np.flatnonzero(u & (y == 0))
        i, j = (np.repeat(a, len(b)), np.tile(b, len(a)))
        if match is not None:
            keep = match[i] == match[j]
            i, j = (i[keep], j[keep])
        if len(i):
            group.append(np.full(len(i), len(group), int))
            lhs.append(i)
            rhs.append(j)
    check(len(group) >= 2, 'too few informative sites')
    a, b, c = map(np.concatenate, (lhs, rhs, group))
    check(min(len(np.unique(a)), len(np.unique(b))) >= 10, 'too few per class')
    return (a, b, c)


def panel(y, s, mask, pred, match=None):
    a, b, c = pairs(y, s, mask, match)
    n = np.bincount(c)
    share = n / len(c)
    info = dict(
        people=int(mask.sum()),
        paired_people=len(np.unique(np.r_[a, b])),
        informative_sites=len(n),
        pairs=len(c),
        effective_sites=float(1 / (share @ share)),
    )
    rows = {}
    w = {}
    for k, p in pred.items():
        check(len(p) == len(mask) and np.isfinite(p[mask]).all(), 'missing predictions')
        q = wins(p[a] - p[b])
        z = np.bincount(c, weights=q, minlength=len(n))
        w[k] = (q, z)
        row = dict(auc=q.mean(), points=q.sum(), equal_site=(z / n).mean(), ties=(q == 0.5).sum())
        if match is None:
            row.update(ap=average_precision_score(y[mask], p[mask]))
        rows[k] = row
    return (info, rows, w, n)


def compare(y, s, mask, pred, contrasts=CONTRASTS, match=None):
    info, rows, w, n = panel(y, s, mask, pred, match)
    # Resample sites as blocks, using the same draws for every contrast.
    weights = rng(10).multinomial(len(n), np.ones(len(n)) / len(n), size=10000)
    denom = weights @ n
    deltas = {}
    for name, (u, v) in contrasts.items():
        a = w[u][1] - w[v][1]
        dist = weights @ a / denom
        r = dict(
            first=u,
            second=v,
            delta=a.sum() / n.sum(),
            net_points=a.sum(),
            fixed_95=np.quantile(dist, [0.025, 0.975]),
            equal_delta=(a / n).mean(),
        )
        if match is None:
            r['ap_delta'] = rows[u]['ap'] - rows[v]['ap']
        deltas[name] = r
    return dict(sample=info, models=rows, contrasts=deltas)


def jack(obs, values):
    v = np.asarray(values, dtype=float)
    n = len(v)
    check(n >= 3 and np.isfinite(v).all(), 'incomplete deletions')
    se = float(np.sqrt((n - 1) / n * np.sum((v - v.mean()) ** 2)))
    return dict(
        estimate=obs,
        refits=n,
        se=se,
        approx95=obs + t.ppf(0.975, n - 1) * se * np.array([-1.0, 1.0]),
        negative=int((v < 0).sum()),
        zero=int((v == 0).sum()),
        positive=int((v > 0).sum()),
    )


def refit_report(records, observed):
    out = {}
    for view, entries in records.items():
        checks = {}
        for key, (a, b) in CONTRASTS.items():
            checks[key] = {}
            for met, delta in (('auc', 'delta'), ('equal_site', 'equal_delta'), ('ap', 'ap_delta')):
                vals = [m[a][met] - m[b][met] for _, m in entries]
                checks[key][met] = jack(observed['contrasts'][key][delta], vals)
        out[view] = dict(metrics=checks)
    return out
