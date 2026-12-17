"""One disjoint held-out site per person. Independent rank checks and penalty controls."""

import numpy as np
from scipy.linalg import solve

from . import check, ARMS
from .reporting import COMPARISONS
from .engine import ridge
from .metrics import compare


def independent_points(y, s, v):
    points = total = 0
    for site in set(s):
        a = v[(s == site) & (y == 1)]
        b = v[(s == site) & (y == 0)]
        if len(a) and len(b):
            gap = a[:, None] - b[None, :]
            points += np.where(abs(gap) <= 1e-12, 0.5, (gap > 0).astype(float)).sum()
            total += gap.size
    return (float(points), int(total))


def augmented(k, y, train, lam=10.0):
    ix = np.where(train)[0]
    n = len(ix)
    a = np.ones((n + 1, n + 1))
    a[:n, :n] = k[np.ix_(ix, ix)] + np.eye(n) * lam
    a[n, n] = 0.0
    w = solve(a, np.r_[y[ix], 0.0], assume_a='sym')
    return k[np.ix_(np.flatnonzero(~train), ix)] @ w[:-1] + w[-1]


def score(study, permille=10, full=True):
    s, y = (study.s, study.y)
    maps = {}
    coef = {}
    err = 0.0
    flipped = 0.0
    num = 0
    checks = 0
    projection = 0.0
    counts = np.zeros((2, len(y)), int)
    coverage = np.zeros(len(s), int)
    for i in study.sites:
        f = study.fold([i], permille, extra=full, verify=full)
        projection = max(projection, f.projection_error)
        te = ~f.train
        coverage[te] += 1
        counts[:, te] = np.stack([f.rare[te], f.absent[te]])

        for lam in ([10, 1, 100] if full else [10]):
            now = maps.setdefault(lam, {})
            for k, kernel in f.kernels.items():
                if lam != 10 and k not in ARMS:
                    continue
                if full and k in ('direct', 'graph') and (lam == 10):
                    v, w = ridge(kernel, y, f.train, lam, (f.kernels['anchor'], f.blocks[k]))
                    coef.setdefault(k, np.zeros(len(y)))[te] = w
                else:
                    v = ridge(kernel, y, f.train, lam)
                num += 1
                now.setdefault(k, np.full(len(y), np.nan))[te] = v
                if k in ARMS and full and (lam == 10):
                    err = max(err, float(np.max(abs(v - augmented(kernel, y, f.train)))))
                    # Flipping every held-out label must leave predictions unchanged.
                    yy = y.copy()
                    yy[te] = 1 - y[te]
                    flipped = max(flipped, float(abs(v - ridge(kernel, yy, f.train)).max()))
                    checks += 1

    check(
        (coverage == 1).all()
        and all(np.isfinite(v).all() for z in maps.values() for v in z.values()),
        'incomplete prediction vector',
    )
    check(err < 1e-10 and flipped == 0 and (projection < 1e-08), 'verification')
    if full:
        check(np.array_equal(maps[10]['unseen'], maps[10]['anchor']), 'impossible training signal')
    info = dict(
        fits=num,
        augmented_checks=checks,
        augmented_max_error=err,
        max_change_flipped=flipped,
        max_walk_difference=projection,
    )
    return (maps, counts, coef, info)


def baseline(study, progress=True):
    maps, counts, coef, verification = score(study)
    ix = study.mixed[10]
    y, s = (study.y, study.s)
    target = compare(y, s, ix, maps[10], COMPARISONS)
    for model, p in maps[10].items():
        u, n = independent_points(y[ix], s[ix], p[ix])
        check(
            n == target['sample']['pairs'] and u == target['models'][model]['points'],
            'rank audit',
        )
    v = target['contrasts']
    check(
        v['half_total']['net_points'] == v['rescaling']['net_points'] + v['half_rare']['net_points'],
        'rescaling identity',
    )
    if progress:
        print('Independent rank and solver checks passed.', flush=True)
    return ({'mixed': target}, maps, counts, coef, verification)


def sensitivity(study, maps):
    y, s = (study.y, study.s)
    mixed = study.mixed[10]
    views = {}
    for lam in (1, 100):
        views['penalty_' + str(lam)] = compare(y, s, mixed, maps[lam])
    # Refit at each cutoff and evaluate the same rows in every comparison.
    for f in (5, 20):
        extra, _, _, _ = score(study, f, full=False)
        views['permille_' + str(f) + '_same_rows'] = compare(y, s, mixed, extra[10])
    return views
