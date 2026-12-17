"""Delete each site, rebuild the analysis population and refit all remaining outer folds."""

from itertools import combinations

import numpy as np

from . import check, ARMS
from .engine import ridge
from .metrics import panel, refit_report


def delete(study, observed, progress=True):
    s, y = (study.s, study.y)
    sites = study.sites
    m = len(sites)
    check(np.array_equal(sites, np.arange(m)), 'site indexing changed')
    empty = (m, len(s))
    preds = {k: np.full(empty, np.nan) for k in ARMS}
    mixed = np.zeros(empty, bool)
    seen = np.zeros(empty, int)

    # The two ordered exclusions share a training set.
    for h, (i, j) in enumerate(combinations(sites, 2), 1):
        fold = study.fold((i, j))
        te = np.flatnonzero(~fold.train)
        pred = {k: ridge(fold.kernels[k], y, fold.train) for k in ARMS}
        for gone, held in ((i, j), (j, i)):
            target = s[te] == held
            q = te[target]
            check((s[q] != gone).all() and (not fold.train[q].any()), 'incomplete exclusion')
            mixed[gone, q] = fold.mixed[q]
            seen[gone, q] += 1
            for k, v in pred.items():
                preds[k][gone, q] = v[target]
        if progress and h % 100 == 0:
            print('Double exclusions', h, flush=True)

    # Each row gets one prediction for every deletion except its own site.
    check(np.array_equal(seen, (sites[:, None] != s[None, :]).astype(int)), 'bad role counts')
    for z in preds.values():
        check(np.array_equal(np.isfinite(z), seen == 1), 'bad deletion coverage')

    entries = []
    for i in sites:
        entries.append(panel(y, s, mixed[i], {key: v[i] for key, v in preds.items()})[:2])
    return dict(views=refit_report({'reclassified': entries}, observed))
