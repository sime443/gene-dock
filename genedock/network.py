"""Similarity matrices and batched symmetric network propagation."""

import math
from dataclasses import dataclass

import numpy as np
from scipy import sparse

from . import check


@dataclass(frozen=True)
class Layer:
    """One positive weight per unordered pair of gene indices."""

    n: int
    a: np.ndarray
    b: np.ndarray
    w: np.ndarray

    def transition(self):
        check(self.a.ndim == 1 and self.a.shape == self.b.shape == self.w.shape
              and np.isfinite(self.w).all() and (self.w > 0).all()
              and (self.a >= 0).all() and (self.a < self.b).all()
              and (self.b < self.n).all(), "Invalid undirected edge")
        half = sparse.csr_matrix((self.w, (self.a, self.b)), shape=(self.n, self.n))
        check(half.nnz == len(self.w), "Repeated undirected edge")
        adjacency = (half + half.T).tocsr()
        degree = np.asarray(adjacency.sum(axis=1)).ravel()
        isolated = degree == 0
        degree[isolated] = 1
        scale = sparse.diags(degree ** (-0.5))
        return (scale @ adjacency @ scale + sparse.diags(isolated.astype(float))).tocsr()


def kernel(x):
    """Cosine similarity; empty rows have zero contribution."""
    if sparse.issparse(x):
        x = x.tocsr()
        sizes = np.sqrt(x.multiply(x).sum(1).A1)
        scaled = (sparse.diags(1 / np.where(sizes > 1e-12, sizes, 1.0)) @ x).tocsr()
        return (scaled @ scaled.T).toarray()
    sizes = np.linalg.norm(x, axis=1)
    scaled = x / np.where(sizes > 1e-12, sizes, 1.0)[:, None]
    return scaled @ scaled.T


def direct(x, op):
    """Use gene similarity as a fallback only when both projections are empty."""
    pathways = kernel(x @ op)
    genes = kernel(x)
    empty = np.diag(pathways) == 0
    fill = pathways + genes * (empty[:, None] & empty)
    return {"genes": genes, "fill": fill, "pathways": pathways}


def walk(x, adj, op, restart=0.30, batch=112):
    """Compute X r (I - (1-r) A)^-1 P by Clenshaw recurrence on [-1, 1].

    Identity transitions preserve the projection of isolated nodes. The residual
    divided by the restart probability bounds each column's solution error.
    """
    check(0 < restart <= 1 and batch > 0 and adj.shape == (x.shape[1], op.shape[0])
          and adj.shape[0] == adj.shape[1] and np.isfinite(x.data).all()
          and (x.data >= 0).all(), "Invalid propagation inputs")
    isolated = adj.diagonal() == 1.0
    keep = np.flatnonzero(~isolated)
    if restart == 1 or len(keep) == 0:
        return (x @ op).toarray(), {"max_bound": 0.0, "terms": 1}

    projected = (x[:, isolated] @ op[isolated]).toarray()
    a = adj[keep, :][:, keep].tocsr()
    x0 = x[:, keep].tocsr()
    proj = op[keep].T.tocsr()
    twice = a * 2
    beta = 1 - restart
    d = math.sqrt(1 - beta * beta)
    q = beta / (1 + d)
    scale = restart / d
    order = math.ceil(math.log(1e-12 * (1 - q) / (2 * scale)) / math.log(q)) - 1
    check(1 <= order <= 250, "Unstable polynomial order")
    max_error = 0.0
    for start in range(0, x.shape[0], batch):
        sl = slice(start, start + batch)
        k = x0[sl].tocoo()
        src = (k.col, k.row)
        v = np.zeros((len(keep), k.shape[0]))
        v[src] = 2 * scale * (q ** order) * k.data
        u = np.zeros_like(v)
        for j in range(order - 1, 0, -1):
            z = twice @ v
            z -= u
            z[src] += 2 * scale * (q ** j) * k.data
            u, v = v, z
        sol = a @ v
        sol -= u
        sol[src] += scale * k.data
        residual = a @ sol
        residual *= beta
        residual[src] += restart * k.data
        residual -= sol
        bound = float(np.linalg.norm(residual, axis=0).max() / restart)
        check(np.isfinite(bound) and bound < 1e-8 and sol.min() > -1e-9,
              "Propagation failed to converge")
        max_error = max(max_error, bound)
        np.maximum(sol, 0, out=sol)
        projected[sl] += (proj @ sol).T
    return projected, {"terms": order + 1, "max_bound": max_error}


def layerwalk(x, g, layer, restart=0.30):
    return walk(x, layer.transition(), g.membership, restart)
