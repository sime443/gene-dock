"""A sealed study can run the adaptive policies without frozen benchmark scores."""

from dataclasses import replace
import json
import unittest
from unittest.mock import patch

import numpy as np

from genedock.adaptive import ARMS, COMPARISONS, POLICIES
from genedock.studies import adaptive, analysis
from test_workflow import fixture


def study(sizes, no_pairs_at=()):
    g, c, _, _ = fixture()
    sites = np.repeat(np.arange(len(sizes)), sizes)
    labels = c.y.copy()
    labels[np.isin(sites, no_pairs_at)] = 0
    return analysis.ProjectStudy(replace(c, site=sites, y=labels), g)


class LocalAdaptive(unittest.TestCase):
    def test_sealed_demo_uses_inner_folds_without_frozen_scores(self):
        with patch("genedock.adaptive.analysis.load", side_effect=AssertionError), \
             patch("genedock.adaptive.results.reference", side_effect=AssertionError):
            result = adaptive.demo("KIRC")
        self.assertEqual(result["mode"], "synthetic")
        self.assertEqual(result["project"], "KIRC")
        self.assertEqual(result["status"], "supported")
        self.assertEqual(result["support"], dict(splits=8, supported_splits=8, informative=8,
                                                  supported_informative=8, pairs=766, supported_pairs=766))
        self.assertEqual(result["models"]["adaptive"]["points"], 460)
        self.assertEqual(result["models"]["reference"]["points"], 461)
        self.assertEqual(result["choices"]["adaptive"]["quarter"]["pairs"], 180)
        # No input fields, gene symbols, site codes, individual identifiers or predictions.
        self.assertEqual(set(result), {"mode", "schema", "project", "status", "choices",
                                       "support", "models", "effective", "differences"})
        self.assertNotRegex(json.dumps(result, allow_nan=False), r"DEMO\d|P\d{6}|S\d{3}")

    def test_existing_fixed_scores_and_extra_comparisons_agree(self):
        obj = study([20] * 8)
        result = adaptive.evaluate(obj, "UVM")
        self.assertEqual(result["mode"], "research")
        self.assertEqual(tuple(result["models"]), ARMS + POLICIES)
        fixed = analysis.evaluate(obj, "UVM", mode="research")
        for key in ("anchor", "direct", "graph"):
            self.assertAlmostEqual(fixed["models"][key], result["models"][key]["auc"], delta=.000501)
        self.assertEqual(adaptive.COMPARISONS, {
            **COMPARISONS,
            "adaptive_genes": ("adaptive", "genes"),
            "gene_physical_genes": ("gene_physical", "genes"),
            "gene_physical_base": ("gene_physical", "anchor"),
            "graph_path": ("graph", "path"),
        })
        self.assertEqual(result["differences"].keys(), adaptive.COMPARISONS.keys())
        for key, (left, right) in adaptive.COMPARISONS.items():
            d = result["differences"][key]
            diff = result["models"][left]["points"] - result["models"][right]["points"]
            self.assertEqual(d["gained"] - d["lost"], diff)
            self.assertEqual(d["delta"], round(diff / result["support"]["pairs"], 7))

    def test_five_sites_support_outer_scores_but_force_inner_fallback(self):
        result = adaptive.evaluate(study([32] * 5), "READ")
        self.assertEqual(result["status"], "fallback_only")
        self.assertEqual(result["support"]["supported_pairs"], 0)
        for name in POLICIES:
            self.assertEqual(result["models"][name], result["models"]["anchor"])
            self.assertEqual(result["choices"][name]["fallback"], dict(splits=5, pairs=1280))

    def test_partial_support_includes_fallback_pairs_in_both_denominators(self):
        # The first four sites cannot be paired with every other omitted site
        # while leaving >100 training people. The final two qualify.
        result = adaptive.evaluate(study([39, 29, 29, 29, 19, 15]), "OV")
        self.assertEqual(result["status"], "partial_fallback")
        support = result["support"]
        self.assertEqual(support["supported_splits"], 2)
        self.assertEqual(support["supported_pairs"], 9 * 10 + 7 * 8)
        self.assertEqual(support["pairs"], 19 * 20 + 3 * 14 * 15 + 9 * 10 + 7 * 8)
        for name in POLICIES:
            counts = result["choices"][name]
            self.assertEqual(counts["fallback"]["pairs"], support["pairs"] - support["supported_pairs"])
            self.assertEqual(sum(v["pairs"] for v in counts.values()), support["pairs"])

    def test_supported_splits_without_scored_pairs_are_fallback_only(self):
        obj = study([39, 29, 29, 29, 19, 15], no_pairs_at=(4, 5))
        result = adaptive.evaluate(obj, "THYM")
        self.assertEqual(result["support"]["supported_splits"], 2)
        self.assertEqual(result["support"]["supported_informative"], 0)
        self.assertEqual(result["status"], "fallback_only")

    def test_private_text_cannot_be_passed_as_code_or_mode(self):
        with self.assertRaisesRegex(ValueError, "Unknown project"):
            adaptive.evaluate(None, "unknown")
        with self.assertRaisesRegex(ValueError, "Unknown study mode"):
            adaptive.evaluate(None, "ACC", mode="local free text")


if __name__ == "__main__":
    unittest.main()
