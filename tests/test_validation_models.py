"""Offline synthetic tests for the locked prostate transfer comparison."""

from dataclasses import replace
import json
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from genedock.adaptive.transport import target_predictions
from genedock.cohort import Cohort
from genedock.series.analysis import operators
from genedock.studies import validation
from test_workflow import fixture


def cohorts():
    graph, c, _, _ = fixture()
    a, b = np.split(c.x.toarray(), [120])
    a[0] = 0
    source = Cohort(sparse.csr_matrix(a), c.y[:120], c.site[:120], c.loss[:120])
    b[:, 13] = 1  # Common in the target but rare on the source.
    b[0] = 0       # Unmapped.
    b[2, 12:] = 0  # Common only.
    b[5, :12] = 0  # Rare only.
    # The final site has only one outcome and must not contribute any pairs.
    site = np.repeat([8, 93, 214, 512], [18, 10, 8, 4])
    y = c.y[120:].copy()
    y[-4:] = 0
    target = Cohort(sparse.csr_matrix(b), y, site, c.loss[120:] + 3)
    return graph, source, target


class FixedStudyTests(unittest.TestCase):
    def setUp(self):
        self.enterContext(threadpool_limits(limits=1))
        self.g, self.source, self.target = cohorts()

    def test_four_fits_source_only_and_agreement_with_frozen_recipes(self):
        expected_keep, expected = target_predictions(self.source, self.target, self.g,
                                                      operators(self.g))
        with patch.object(validation, "ridge", wraps=validation.ridge) as fit:
            mixed, scores = validation._predict(self.source, self.target, self.g)
            self.assertEqual(fit.call_count, 4)
            for call in fit.call_args_list:
                _, y, train = call.args
                np.testing.assert_array_equal(y[train], self.source.y[1:])
                np.testing.assert_array_equal(y[~train], np.zeros(39))
        altered = replace(self.target, site=self.target.site[::-1], y=1 - self.target.y)
        other_mixed, other_scores = validation._predict(self.source, altered, self.g)
        np.testing.assert_array_equal(mixed, expected_keep)
        np.testing.assert_array_equal(mixed, other_mixed)
        self.assertEqual(tuple(scores), ("anchor", "genes", "physical", "gene_physical"))
        for arm in scores:
            np.testing.assert_array_equal(scores[arm][mixed], expected[arm])
            np.testing.assert_array_equal(scores[arm], other_scores[arm])

    def test_within_site_pairs_only_and_full_precision_aggregates(self):
        d = validation.evaluate(self.source, self.target, self.g)
        self.assertEqual(json.loads(json.dumps(d, allow_nan=False)), d)
        self.assertEqual(set(d), {"sample", "models", "differences", "resampling"})
        self.assertEqual(set(d["models"]), set(validation.MODELS))
        self.assertEqual(set(d["differences"]), {"primary", "vs_physical", "vs_anchor"})
        sample = d["sample"]
        for name, value in dict(eligible=40, mapped=39, mixed=37, paired_people=33,
                                positive=17, negative=16, informative_sites=3, pairs=97).items():
            self.assertEqual(sample[name], value)
        self.assertAlmostEqual(sample["effective_sites"], 97**2 / (56**2 + 25**2 + 16**2))
        self.assertAlmostEqual(sample["maximum_share"], 56 / 97)
        for model in d["models"].values():
            self.assertEqual(set(model), {"points", "auc", "equal"})
            self.assertEqual(model["auc"], model["points"] / 97)
        for name, second in zip(("primary", "vs_physical", "vs_anchor"),
                                ("genes", "physical", "anchor"), strict=True):
            row = d["differences"][name]
            self.assertEqual(set(row), {"delta", "equal", "fixed", "omit", "gained", "lost"})
            for key, metric in (("delta", "auc"), ("equal", "equal")):
                self.assertAlmostEqual(row[key], d["models"]["gene_physical"][metric]
                                       - d["models"][second][metric])
            self.assertAlmostEqual(row["delta"], (row["gained"] - row["lost"]) / 97)

    def test_contrasts_ties_omissions_and_paired_site_bootstrap(self):
        # Known rankings on the three informative sites, then an irrelevant site.
        y = self.target.y[1:]
        s = self.target.site[1:]
        mixed = np.ones(len(s), bool)
        mixed[[1, 4]] = False
        pred = {k: np.zeros(len(s)) for k in validation.MODELS}
        pred["gene_physical"] = np.select([s == 8, s == 93], [y, -y])
        d = validation._summarize(self.target, mixed, pred)["differences"]["primary"]
        net = np.array([28., -12.5, 0])
        n = np.array([56, 25, 16])
        self.assertEqual((d["gained"], d["lost"]), (28, 12.5))
        self.assertAlmostEqual(d["equal"], 0)
        self.assertAlmostEqual(d["delta"], sum(net) / sum(n))
        omitted = [(sum(net) - a) / (sum(n) - b) for a, b in zip(net, n, strict=True)]
        np.testing.assert_allclose(d["omit"], [min(omitted), max(omitted)])
        from itertools import product
        draws = np.array(list(product(range(3), repeat=3)))
        estimates = net[draws].sum(1) / n[draws].sum(1)
        np.testing.assert_allclose(d["fixed"], np.quantile(estimates, [.025, .975]))

    def test_does_not_pool_when_target_support_is_inadequate(self):
        t = self.target
        with self.assertRaisesRegex(ValueError, "collection sites"):
            validation.evaluate(self.source, replace(t, site=t.y), self.g)
        # Sufficient cases per outcome globally but only two informative sites.
        with self.assertRaisesRegex(ValueError, "informative"):
            validation.evaluate(self.source, replace(t, y=t.y * (t.site < 214)), self.g)
        y = np.zeros(len(t.y), int)
        y[[1, 19, 29]] = 1
        with self.assertRaisesRegex(ValueError, "ten paired"):
            validation.evaluate(self.source, replace(t, y=y), self.g)

    def test_invalid_cohorts_rejected(self):
        t = self.target
        with self.assertRaisesRegex(ValueError, "separate target"):
            validation.evaluate(self.source, self.source, self.g)
        for target in (replace(t, site=-t.site), replace(t, y=t.y + 1),
                       replace(t, x=t.x[:, :-1]), replace(t, loss=t.loss[:-1])):
            with self.assertRaises(ValueError):
                validation.evaluate(self.source, target, self.g)
        source = replace(self.source, y=np.zeros_like(self.source.y))
        with self.assertRaisesRegex(ValueError, "source support"):
            validation.evaluate(source, t, self.g)


if __name__ == "__main__":
    unittest.main()
