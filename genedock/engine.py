"""Site exclusions, fold-specific features, symmetric diffusion and ridge with a free intercept."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve

from . import check
from .cohort import data
from .network import direct as components, layerwalk, kernel


def frequency(x, sites, exclude, permille):
    """Use all eligible training profiles in the frequency denominator."""
    check(type(permille) is int and 0 < permille < 1000, 'invalid cut-off')
    train = ~np.isin(sites, exclude)
    check(x.shape[0] == len(sites) and train.any() and (not train.all()), 'no valid split')
    count = x[train].getnnz(axis=0)
    return (count * 1000 >= permille * int(train.sum()), count == 0)


def columns(x, mask):
    out = x.multiply(mask).tocsr()
    out.eliminate_zeros()
    return out


def transform(common, rare, missing, train):
    a = np.column_stack((common, rare, missing)).astype(float)
    check(train.dtype == bool and train.shape == (len(a),) and train.any(), 'invalid row selector')
    check(np.isfinite(a).all() and (a >= 0).all(), 'invalid counts')
    a = np.log1p(a)
    z = a[train]
    sd = z.std(0)
    use = z.max(0) > z.min(0)
    v = np.zeros_like(a)
    v[:, use] = (a[:, use] - z[:, use].mean(0)) / sd[use]
    return v


def count_kernel(xc, xr, missing, train):
    v = transform(xc.getnnz(1), xr.getnnz(1), missing, train)
    return v @ v.T / 3.0


def blend(x, op):
    r = components(x, op)
    return 0.5 * (r['genes'] + r['fill'])


def ridge(k, y, train, penalty=10.0, parts=None):
    """Fit using only the training square and training labels, predict on its complement."""
    check(
        0 < penalty and np.isfinite(penalty) and k.shape == (len(y), len(y)),
        'shape or penalty',
    )
    check(
        train.dtype == bool and train.shape == (len(y),) and 0 < train.sum() < len(y),
        'bad fold',
    )
    t = np.flatnonzero(train)
    v = np.flatnonzero(~train)
    check(set(y[t]) == {0, 1}, 'need both training classes')
    gram = k[np.ix_(t, t)]
    gram.flat[::len(t) + 1] += penalty
    # Solve both right-hand sides with a single factorization for the free intercept.
    sol = cho_solve(
        cho_factor(gram, lower=True, overwrite_a=True, check_finite=True),
        np.column_stack((y[t], np.ones(len(t)))),
    )
    bias = sol[:, 0].sum() / sol[:, 1].sum()
    coef = sol[:, 0] - bias * sol[:, 1]
    z = k[np.ix_(v, t)] @ coef + bias
    check(np.isfinite(z).all() and abs(coef.sum()) < 1e-09, 'invalid prediction')
    if parts is None:
        return z
    shared, added = parts
    other = shared[np.ix_(v, t)] @ coef + bias
    rare = added[np.ix_(v, t)] @ coef
    check(np.max(abs(z - other - rare)) < 1e-10, 'bad decomposition')
    return (z, rare)


@dataclass
class Fold:
    train: np.ndarray
    mixed: np.ndarray
    rare: np.ndarray
    absent: np.ndarray
    n_common: int
    kernels: dict
    blocks: dict
    projection_error: float


class Study:
    def __init__(self, folder):
        g, c, keep, groups = data(folder)
        self._bind(g, c, keep, groups)
        self.tp = self.x[:, g.symbols['TP53']].toarray().ravel().astype(int)

    def _bind(self, g, c, keep, groups):
        """Share fold inputs without requiring a particular marker or outcome."""
        self.g = g
        self.c = c
        self.keep = keep
        self.x = c.x[keep].tocsr()
        self.s = c.site[keep]
        self.y = c.y[keep].astype(int)
        self.missing = c.loss[keep]
        self.sites = np.unique(self.s)
        self.mixed = {k: q == 'mixed' for k, q in groups.items()}
        self.burden = self.x.getnnz(1)
        self.op = g.membership
        self.layers = (g.physical, g.dependency)
        self.cache = None

    def prepare(self):
        # Cache columns that can be common after any two exclusions.
        smallest = len(self.c.y) - sum(sorted(np.bincount(self.c.site))[-2:])
        pool = np.flatnonzero(self.c.x.getnnz(0) * 1000 >= 5 * smallest)
        basis = sparse.eye(self.x.shape[1], format='csr')[pool]
        entries = []
        for layer in self.layers:
            z, _ = layerwalk(self.x, self.g, layer)
            h, _ = layerwalk(basis, self.g, layer)
            entries.append((z, h))
        self.cache = (pool, entries)
        return self

    def projection(self, xc, xr, verify=None):
        check(self.cache is not None, 'prepare first')
        pool, entries = self.cache
        w = xc[:, pool]
        check(w.nnz == xc.nnz, 'a common column is outside cache')
        r = 0.0
        err = 0.0
        for layer, (base, op) in zip(self.layers, entries, strict=True):
            # Linear projection lets us subtract the common component from the full walk.
            z = base - w @ op
            z[xr.getnnz(1) == 0] = 0.0
            check(np.min(z) > -1e-08, 'negative graph residual')
            z[np.abs(z) < 1e-11] = 0.0
            if verify is not None:
                ix = np.unique(np.r_[np.flatnonzero(verify)[:8], xr.getnnz(1).argmax()])
                independent, _ = layerwalk(xr[ix], self.g, layer)
                err = max(err, float(abs(independent - z[ix]).max()))
                check(err < 1e-08, 'cache check failed')
            r = r + 0.5 * kernel(z)
        return (r, err)

    def fold(self, omit, permille=10, extra=False, verify=False):
        check(
            permille in (5, 10, 20)
            and len(set(omit)) == len(omit)
            and 1 <= len(omit) <= 2
            and set(omit) <= set(self.sites),
            'bad exclusion',
        )
        common, absent = frequency(self.c.x, self.c.site, omit, permille)
        train = ~np.isin(self.s, omit)
        xc = columns(self.x, common)
        xr = columns(self.x, ~common)
        rare = xr.getnnz(1)
        check(np.array_equal(xc.getnnz(1) + rare, self.burden), 'profile partition')
        mixed = (rare > 0) & (xc.getnnz(1) > 0)
        if len(omit) == 1:
            check(np.array_equal(mixed[~train], self.mixed[permille][~train]), 'rare mask drift')

        c = blend(xc, self.op)
        b = count_kernel(xc, xr, self.missing, train)
        parts = components(xr, self.op)
        r = 0.5 * (parts['genes'] + parts['fill'])
        g, error = self.projection(xc, xr, ~train if verify else None)
        a = c + b
        diag = a.copy()
        diag.flat[::len(a) + 1] += np.diag(r)
        ks = {'anchor': a, 'direct': a + r, 'graph': a + g, 'diagonal': diag}
        add = {'direct': r, 'graph': g}

        un = columns(xr, absent)
        check(un[train].nnz == 0, 'novelty leakage')
        if extra:
            seen = columns(xr, ~absent)
            seen_direct = blend(seen, self.op)
            # Only held-out rows can have hits absent in training.
            pr = []
            for layer, (base, op) in zip(self.layers, self.cache[1], strict=True):
                z = base - xc[:, self.cache[0]] @ op
                z[rare == 0] = 0.0
                z[np.abs(z) < 1e-11] = 0.0
                z[~train] = layerwalk(seen[~train], self.g, layer)[0]
                z[seen.getnnz(1) == 0] = 0.0
                z[np.abs(z) < 1e-11] = 0.0
                pr.append(kernel(z))
            seen_graph = 0.5 * (pr[0] + pr[1])
            for modified, full in [(seen_direct, r), (seen_graph, g)]:
                check(
                    np.max(abs((modified - full)[np.ix_(train, train)])) < 1e-12,
                    'training shifted',
                )
            ks.update(
                common=c,
                half=0.5 * c,
                half_direct=0.5 * (c + r),
                half_graph=0.5 * (c + g),
                half_split=0.5 * c + 0.25 * (r + g),
                unscaled=c + r,
                counts=b,
                rare_gene=a + parts['genes'],
                rare_path=a + parts['fill'],
                seen_direct=a + seen_direct,
                seen_graph=a + seen_graph,
                unseen=a + blend(un, self.op),
            )
        return Fold(train, mixed, rare, un.getnnz(1), int(common.sum()), ks, add, error)
