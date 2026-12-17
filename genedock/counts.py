"""Post-result count-weight review. Separate feature construction and centered ridge fits."""

from itertools import combinations

import numpy as np

from . import check
from .metrics import compare, panel, jack
from scipy.linalg import solve


def predict_fold(k, y, train, test):
    """Exact centered kernel ridge with a free intercept fitted on training rows."""
    a = k[np.ix_(train, train)]
    b = k[np.ix_(test, train)]
    ym = y[train].mean()
    col = a.mean(0)
    b = b - col - b.mean(1)[:, None] + col.mean()
    a = a - col - col[:, None] + col.mean()
    a.flat[::len(a) + 1] += 10.0
    w = solve(a, y[train] - ym, assume_a='pos', check_finite=True)
    return b @ w + ym


# Each tuple weights the common, rare and unresolved counts, in that order.
WEIGHTS = {
    'zero': (0.0, 0.0, 0.0),
    'hundredth': (0.01,) * 3,
    'tenth': (0.1,) * 3,
    'one': (1.0,) * 3,
    'ten': (10.0,) * 3,
    'common_count': (1.0, 0.0, 0.0),
    'rare_count': (0.0, 1.0, 0.0),
    'unresolved_count': (0.0, 0.0, 1.0),
    'both_counts': (1.0, 1.0, 0.0),
}
ALT = {'direct_added': ('direct', 'anchor'), 'direct_vs_diag': ('direct', 'diagonal')}


def cosine(a):
    v = (a @ a.T).toarray()
    d = np.sqrt(v.diagonal())
    d[d == 0] = 1.0
    return v / np.outer(d, d)


def similarity(x, paths):
    genes = cosine(x)
    path = cosine(x @ paths)
    blank = path.diagonal() == 0
    path[np.ix_(blank, blank)] = genes[np.ix_(blank, blank)]
    return (genes + path) * 0.5


def matrices(study, excluded):
    take = ~np.isin(study.c.site, excluded)
    train = take[study.keep]
    freq = study.c.x[take].sum(axis=0).A1 / take.sum()
    rare = freq < 0.01
    check(np.any(train) and np.any(~train), 'split')
    a = study.x[:, ~rare]
    b = study.x[:, rare]
    c = similarity(a, study.op[~rare])
    r = similarity(b, study.op[rare])
    z = np.column_stack([a.sum(axis=1).A1, b.sum(axis=1).A1, study.missing])
    return (c, r, z, train)


def raw_predictions(c, r, y, train):
    d = np.diag(r)
    return {
        k: predict_fold(g, y, train, ~train)
        for k, g in [('anchor', c), ('direct', c + r), ('diagonal', c + np.diag(d))]
    }


def counted(z, train, weight):
    x = np.log1p(z)
    ref = x[train]
    s = np.std(ref, axis=0)
    m = np.ptp(ref, axis=0) > 0
    v = (x[:, m] - ref[:, m].mean(axis=0)) / s[m]
    return (v * np.asarray(weight)[m]) @ v.T / 3


def weight_review(study, baseline):
    y, s = (study.y, study.s)
    outputs = {
        k: {a: np.full(len(y), np.nan) for a in ['anchor', 'direct', 'diagonal']}
        for k in WEIGHTS
    }
    cnt = np.zeros((len(y), 3), int)
    for i in study.sites:
        c, r, z, train = matrices(study, [i])
        cnt[~train] = z[~train]
        for k, w in WEIGHTS.items():
            b = counted(z, train, w)
            for a, v in raw_predictions(c + b, r, y, train).items():
                outputs[k][a][~train] = v

    ix = (cnt[:, 0] > 0) & (cnt[:, 1] > 0)
    check(
        np.array_equal(ix, study.mixed[10]) and np.array_equal(cnt[:, :2].sum(1), study.burden),
        'membership',
    )
    rows = {k: compare(y, s, ix, p, ALT) for k, p in outputs.items()}

    # With zero and unit weights the independent fits must recover the reference scores.
    m = baseline['mixed']['models']
    for name, subset, reference in [
        ('zero', 'anchor', 'common'),
        ('zero', 'direct', 'unscaled'),
        ('one', 'anchor', 'anchor'),
        ('one', 'direct', 'direct'),
        ('one', 'diagonal', 'diagonal'),
    ]:
        a = rows[name]['models'][subset]
        check(
            a['points'] == m[reference]['points'] and abs(a['ap'] - m[reference]['ap']) < 1e-10,
            'second calculation differs',
        )
    return rows


def raw_refit(study, full, progress=True):
    s, y = (study.s, study.y)
    n = len(study.sites)
    m = np.zeros((n, len(s)), bool)
    preds = {k: np.full(m.shape, np.nan) for k in ('anchor', 'direct', 'diagonal')}
    for num, (i, j) in enumerate(combinations(study.sites, 2), 1):
        c, r, z, tr = matrices(study, [i, j])
        mixed = (z[:, 0] > 0) & (z[:, 1] > 0)
        v = raw_predictions(c, r, y, tr)
        for drop, held in [(i, j), (j, i)]:
            te = s == held
            m[drop, te] = mixed[te]
            for k, values in v.items():
                preds[k][drop, te] = values[te[~tr]]
        if progress and num % 150 == 0:
            print('Count diagnostic double exclusions', num, flush=True)

    series = []
    for i in study.sites:
        check(not m[i, s == i].any(), 'deletion')
        _, scores, _, _ = panel(y, s, m[i], {k: v[i] for k, v in preds.items()})
        series.append(scores)
    out = {}
    for k, (a, b) in ALT.items():
        out[k] = {}
        for metric, key in [('auc', 'delta'), ('equal_site', 'equal_delta'), ('ap', 'ap_delta')]:
            out[k][metric] = jack(
                full['contrasts'][k][key],
                [row[a][metric] - row[b][metric] for row in series],
            )
    return out


def run(study, baseline, progress=True):
    rows = weight_review(study, baseline)
    if progress:
        print('Independent count review reconciled.', flush=True)
    return dict(
        post_result=True,
        weight_grid=rows,
        refit_zero=raw_refit(study, rows['zero'], progress),
    )
