"""Common folds for the main diagnostics and the primary site-deletion refits."""

from dataclasses import dataclass

import numpy as np
from scipy import sparse

from .. import check
from ..cohort import Cohort
from ..engine import Study, blend, columns, count_kernel, frequency
from ..network import kernel
from ..series.analysis import training_ok
from ..series.selection import read_selection
from ..studies.analysis import ProjectStudy
from . import CODES


@dataclass
class Evaluation:
    study: Study
    held: tuple
    target: np.ndarray
    y: np.ndarray
    sites: np.ndarray


def prepare(code, folder, g):
    check(code in CODES, "Unknown analysis")
    needed = ("COAD", "READ") if code == "COAD_READ" else (code,)
    return prepare_selected(code, {k: read_selection(folder, k) for k in needed}, g)


def prepare_selected(code, selections, g):
    """Bind the same in-memory selections that passed the study checks."""
    check(code in CODES, "Unknown analysis")
    if code != "COAD_READ":
        study = ProjectStudy(selections[code].cohort(g), g)
        return Evaluation(study, tuple(study.sites), np.ones(len(study.y), bool), study.y, study.s)
    source, target = selections["COAD"], selections["READ"]
    check(source.people.keys().isdisjoint(target.people), "Participant overlap")
    check({v[0] for v in source.people.values()}.isdisjoint(v[0] for v in target.people.values()),
          "Site overlap")
    a, b = source.cohort(g), target.cohort(g)
    split = np.r_[np.zeros(len(a.y), int), np.ones(len(b.y), int)]
    c = Cohort(sparse.vstack((a.x, b.x), format="csr"), np.r_[a.y, np.zeros_like(b.y)],
               split, np.r_[a.loss, b.loss])
    study = Study.__new__(Study)
    study._bind(g, c, c.burden > 0, {})
    check(training_ok(study, [1]), "Insufficient training support")
    test = b.burden > 0
    return Evaluation(study, (1,), study.s == 1, b.y[test], b.site[test])


def project(x, op):
    z = x @ op
    z[np.abs(z) < 1e-11] = 0
    return kernel(z)


@dataclass
class Fold:
    train: np.ndarray
    mixed: np.ndarray
    rare: sparse.csr_matrix
    absent: np.ndarray
    anchor: np.ndarray
    path: np.ndarray
    physical: np.ndarray
    dependency: np.ndarray

    @property
    def graph(self):
        return .5 * (self.physical + self.dependency)


def fold(study, ops, omit):
    train = ~np.isin(study.s, omit)
    common, absent = frequency(study.c.x, study.c.site, omit, 10)
    check((~common & ~absent).any() and common.any(), "Unsupported feature split")
    x = study.x
    xc, xr = columns(x, common), columns(x, ~common)
    mixed = (xc.getnnz(axis=1) > 0) & (xr.getnnz(axis=1) > 0)
    anchor = blend(xc, study.op) + count_kernel(xc, xr, study.missing, train)
    path = kernel(xr @ study.op)
    return Fold(train, mixed, xr, absent, anchor, path, *(project(xr, op) for op in ops))
