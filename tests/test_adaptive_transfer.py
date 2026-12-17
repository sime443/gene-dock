"""Offline checks of frozen choices and paired evaluation on a synthetic target."""

from dataclasses import replace
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from genedock.adaptive import ARMS, transport
from genedock.cohort import Cohort
from genedock.series.analysis import operators
from test_workflow import fixture


def dense_predictions(source, target, graph, ops):
    """Rebuild two arms using dense arrays and a constrained linear solve."""
    x = np.vstack([c.x.toarray()[c.burden > 0] for c in (source, target)])
    loss = np.concatenate([c.loss[c.burden > 0] for c in (source, target)])
    labels = source.y[source.burden > 0]
    n = len(labels)
    common = source.x.toarray().mean(axis=0) >= .01
    xc, xr = x * common, x * ~common
    keep = (xc[n:].sum(1) > 0) & (xr[n:].sum(1) > 0)
    counts = np.log1p(np.column_stack([xc.sum(1), xr.sum(1), loss]))
    z = (counts - counts[:n].mean(0)) / counts[:n].std(0)

    def cosine(rows):
        unit = rows / np.linalg.norm(rows, axis=1, keepdims=True).clip(min=1e-15)
        return unit @ unit.T

    # Every common feature in this fixture has a pathway assignment.
    anchor = (cosine(xc) + cosine(xc @ graph.membership.toarray())) / 2 + z @ z.T / 3
    network = sum(cosine(xr @ op) for op in ops) / 2
    genes = cosine(xr)

    def predict(k):
        lhs = np.ones((n + 1, n + 1))
        lhs[:n, :n] = k[:n, :n] + 10 * np.eye(n)
        lhs[n, n] = 0
        sol = np.linalg.solve(lhs, np.r_[labels, 0])
        return (k[n:, :n] @ sol[:-1] + sol[-1])[keep]

    return keep, {"genes": predict(anchor + genes),
                  "gene_squared": predict(anchor + (genes + network**2) / 2)}


def credits(scores, positive, negative):
    """Explicitly score each pair, including duplicate people from resampling."""
    return np.array([.5 if abs(scores[i] - scores[j]) <= 1e-12 else float(scores[i] > scores[j])
                     for i in positive for j in negative])


class TargetTransfer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.graph, c, _, _ = fixture()
        cls.ops = operators(cls.graph)
        a, b = np.split(c.x.toarray(), [132])
        a[0] = 0
        b[:, 13] = 1  # Common in target, seen only once in source.
        b[0] = 0      # Unmapped.
        b[4, 12:] = 0  # Common only.
        b[7, :12] = 0  # Rare only.
        cls.source = Cohort(sparse.csr_matrix(a), c.y[:132], c.site[:132], c.loss[:132])
        # Each artificial target site contains only one label. Pooled pairs still exist.
        cls.target = Cohort(sparse.csr_matrix(b), c.y[132:], c.y[132:], c.loss[132:] + 5)

    def setUp(self):
        self.enterContext(threadpool_limits(limits=1))

    def test_target_masked_before_fit_and_invariant_to_labels_and_sites(self):
        with patch.object(transport, "fit", wraps=transport.fit) as fit:
            keep, scores = transport.target_predictions(self.source, self.target, self.graph, self.ops)
        f, y = fit.call_args.args
        np.testing.assert_array_equal(y[f.train], self.source.y[1:])
        np.testing.assert_array_equal(y[~f.train], np.zeros(27))
        altered = replace(self.target, y=1 - self.target.y, site=np.arange(28))
        other_keep, other = transport.target_predictions(self.source, altered, self.graph, self.ops)
        np.testing.assert_array_equal(keep, other_keep)
        for key in ARMS:
            np.testing.assert_array_equal(scores[key], other[key])

    def test_external_source_only_fit_and_pooled_target_ranking(self):
        mask, expected = dense_predictions(self.source, self.target, self.graph, self.ops)
        keep, observed = transport.target_predictions(self.source, self.target, self.graph, self.ops)
        np.testing.assert_array_equal(np.flatnonzero(~keep), [3, 6])
        np.testing.assert_array_equal(keep, mask)
        for arm, pred in expected.items():
            np.testing.assert_allclose(observed[arm], pred, rtol=0, atol=1e-10)
        target = SimpleNamespace(cohort=lambda g: self.target)
        stats = transport.external("LUAD", self.source, target, self.graph, self.ops,
                                   ("genes", "gene_squared", True))
        self.assertEqual([stats[k] for k in ("eligible", "mapped", "evaluated", "pairs")],
                         [28, 27, 25, 13 * 12])
        y = np.delete(self.target.y, [0, 4, 7])
        for policy, arm in (("reference", "genes"), ("adaptive", "gene_squared")):
            self.assertEqual(stats[policy], arm)
            self.assertEqual(stats["models"][policy], stats["models"][arm])
            points = credits(expected[arm], np.flatnonzero(y), np.flatnonzero(1 - y))
            self.assertEqual(stats["models"][policy]["points"], points.sum())

    def test_invalid_source_decisions_rejected_before_target_access(self):
        for code, ok in (("PAAD", False), ("COAD", True)):
            with self.assertRaisesRegex(ValueError, "supported source decision"):
                transport.external(code, None, None, None, None, ("anchor", "anchor", ok))


class PairedBootstrap(unittest.TestCase):
    def setUp(self):
        self.enterContext(threadpool_limits(limits=1))
        i = np.arange(23)
        self.y = ((i * 7) % 23 < 10).astype(int)
        self.scores = dict.fromkeys(ARMS, np.zeros(len(i)))
        self.scores.update(adaptive=(i % 4).astype(float), reference=(i % 5).astype(float))

    def test_resampled_people_match_explicit_pair_counts_and_intervals(self):
        draws = 97
        result = transport.paired(self.y, self.scores, 1, draws)
        pos, neg = np.flatnonzero(self.y), np.flatnonzero(1 - self.y)
        self.assertEqual((result["positive"], result["negative"], result["pairs"]), (10, 13, 130))
        self.assertEqual(result["models"]["anchor"], {"points": 65, "auc": .5})

        def difference(a, b):
            return credits(self.scores["adaptive"], a, b) - credits(self.scores["reference"], a, b)

        changes = result["differences"]["primary"]
        d = difference(pos, neg)
        self.assertAlmostEqual(changes["delta"], d.mean(), places=7)
        self.assertEqual(changes["gained"], d[d > 0].sum())
        self.assertEqual(changes["lost"], -d[d < 0].sum())
        gen = np.random.default_rng([638042, 33, 100, 1])
        left = gen.multinomial(10, [.1] * 10, size=draws)
        right = gen.multinomial(13, [1 / 13] * 13, size=draws)
        sample = [difference(np.repeat(pos, a), np.repeat(neg, b)).mean()
                  for a, b in zip(left, right, strict=True)]
        np.testing.assert_allclose(changes["fixed"], np.percentile(sample, [2.5, 97.5]),
                                   atol=5.1e-8, rtol=0)
        self.assertEqual(result, transport.paired(self.y, self.scores, 1, draws))
        alternate = transport.paired(self.y, self.scores, 0, draws)
        self.assertNotEqual(changes["fixed"], alternate["differences"]["primary"]["fixed"])

    def test_identical_rankings_have_zero_paired_uncertainty(self):
        self.scores["reference"] = self.scores["adaptive"] + 1
        stats = transport.paired(self.y, self.scores, 0, 50)
        self.assertEqual(stats["differences"]["primary"],
                         dict(delta=0, gained=0, lost=0, fixed=[0, 0]))

    def test_insufficient_or_invalid_outcomes_and_misaligned_predictions(self):
        for y in (np.r_[np.ones(9), np.zeros(14)], np.r_[np.zeros(9), np.ones(14)],
                  np.r_[np.ones(10), np.zeros(12), 2]):
            with self.assertRaisesRegex(ValueError, "external outcomes"):
                transport.paired(y, self.scores, 0, 5)
        for bad in (np.zeros(22), np.full(23, np.nan)):
            with self.assertRaisesRegex(ValueError, "external predictions"):
                transport.paired(self.y, dict(self.scores, adaptive=bad), 0, 5)
