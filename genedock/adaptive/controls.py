"""Refit a fixed graph after relabelling the vertices of both network layers."""

from dataclasses import dataclass, replace

import numpy as np

from .. import check, rng
from ..benchmark import independent_points
from ..diagnostics.folds import project
from ..engine import blend, columns, count_kernel, frequency, ridge
from ..metrics import pairs, wins
from ..network import Layer
from ..series.analysis import number, operators
from . import CODES, DRAWS


def relabel(layer, generator):
    """Move both ends together. Keep gene indices and pathway annotations fixed."""
    degree = np.bincount(np.r_[layer.a, layer.b], minlength=layer.n)
    idx = np.arange(layer.n)
    mapping = idx.copy()
    for count in np.unique(degree[degree > 0]):
        block = idx[degree == count]
        if len(block) > 1:
            mapping[block] = generator.permutation(block)
    check(np.array_equal(np.sort(mapping), idx) and np.array_equal(degree[mapping], degree),
          "Invalid graph permutation")
    a, b = mapping[layer.a], mapping[layer.b]
    out = Layer(layer.n, np.minimum(a, b), np.maximum(a, b), layer.w)
    check(np.array_equal(np.bincount(np.r_[a, b], minlength=layer.n), degree),
          "Node degrees changed")
    return out, dict(active=int((degree > 0).sum()), moved=int((idx != mapping).sum()))


@dataclass
class Block:
    train: np.ndarray
    rare: object
    anchor: np.ndarray


def blocks(ev):
    """Outcome-independent folds. Reuse only the graph-invariant part of each fit."""
    study = ev.study
    use = np.zeros(len(study.y), bool)
    coverage = np.zeros(len(use), int)
    batch = []
    for held in ev.held:
        train = study.s != held
        common, _ = frequency(study.c.x, study.c.site, [held], 10)
        xc, xr = columns(study.x, common), columns(study.x, ~common)
        use[~train] = (xc.getnnz(1)[~train] > 0) & (xr.getnnz(1)[~train] > 0)
        coverage[~train] += 1
        a = blend(xc, study.op) + count_kernel(xc, xr, study.missing, train)
        batch.append(Block(train, xr, a))
    check(np.array_equal(coverage, ev.target.astype(int)), "Incomplete control splits")
    return batch, use[ev.target]


def fixed(ev, prepared, ops):
    batch, mixed = prepared
    pred = np.full(len(ev.study.y), np.nan)
    for block in batch:
        k = block.anchor + .5 * (project(block.rare, ops[0]) + project(block.rare, ops[1]))
        pred[~block.train] = ridge(k, ev.study.y, block.train)
    values = pred[ev.target]
    check(np.isfinite(values).all(), "Missing control prediction")
    a, b, group = pairs(ev.y, ev.sites, mixed)
    net = np.bincount(group, weights=wins(values[a] - values[b]))
    score, total = independent_points(ev.y[mixed], ev.sites[mixed], values[mixed])
    check(total == len(a) and score == net.sum(), "Control ranking check failed")
    return dict(points=score, pairs=total, equal=number(np.mean(net / np.bincount(group))))


def trial(g, evaluations, cache, index):
    check(type(index) is int and 1 <= index <= DRAWS, "Invalid control draw")
    physical, p = relabel(g.physical, rng(33, index, 0))
    dependency, d = relabel(g.dependency, rng(33, index, 1))
    ops = operators(replace(g, physical=physical, dependency=dependency))
    scores = {code: fixed(evaluations[code], cache[code], ops) for code in CODES}
    return dict(draw=index, physical=p, dependency=d, scores=scores)
