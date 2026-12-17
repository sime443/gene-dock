"""Exercise the statistical workflow in memory on synthetic binary features."""

import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from genedock import counts
from genedock.benchmark import baseline, sensitivity
from genedock.cohort import Cohort, Graph
from genedock.controls import controls
from genedock.engine import Study
from genedock.network import Layer
from genedock.refits import delete


def fixture():
    rng = np.random.default_rng(72)
    sites = np.repeat(np.arange(5), 32)
    n = len(sites)
    rows = np.arange(n)
    # Each row has common features and a unique column. Some also share
    # a feature with one other site, so its frequency depends on the fold.
    x = np.zeros((n, 12 + n + n // 2))
    x[:, :12] = rng.random((n, 12)) < 0.35
    x[rows, rng.integers(12, size=n)] = 1
    x[rows, 12 + rows] = 1
    paired = rows[rows % 4 != 0]
    x[paired, 12 + n + paired % (n // 2)] = 1
    cohort = Cohort(sparse.csr_matrix(x), rows % 2, sites, rng.integers(3, size=n))

    size = x.shape[1]
    columns = np.arange(size)
    op = sparse.csr_matrix((np.full(size, 12 / size), (columns, columns % 12)))

    def chain(step):
        return Layer(size, columns[:-step], columns[step:], np.ones(size - step))

    graph = Graph(chain(1), chain(7), {"TP53": 0}, op)
    groups = {k: np.full(n, "mixed") for k in (5, 10, 20)}
    return graph, cohort, np.ones(n, dtype=bool), groups


class Workflow(unittest.TestCase):
    def test_synthetic_study(self):
        with patch("genedock.engine.data", return_value=fixture()):
            study = Study(None)
        with threadpool_limits(limits=1):
            study.prepare()
            base, maps, hits, parts, _ = baseline(study, False)
            main = base["mixed"]
            variants = sensitivity(study, maps)
            refits = delete(study, main, False)
            review = counts.run(study, base, False)
            shuffles = controls(study, maps[10], hits, parts)

        # Every site has 16 rows per label and all rows are mixed.
        self.assertEqual(main["sample"]["pairs"], 5 * 16 * 16)
        self.assertEqual(variants["penalty_1"]["sample"]["pairs"], 5 * 16 * 16)
        metrics = refits["views"]["reclassified"]["metrics"]
        self.assertEqual(metrics["direct_added"]["auc"]["refits"], 5)
        self.assertEqual(review["refit_zero"]["direct_added"]["auc"]["refits"], 5)
        for arm in ("direct", "graph"):
            observed = main["contrasts"][arm + "_added"]["delta"]
            for result in shuffles.values():
                self.assertAlmostEqual(result["arms"][arm]["delta"], observed)
