"""Synthetic checks of the diagnostic contrasts on identical held-out profiles."""

from dataclasses import replace
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from genedock import ARMS as ORIGINAL
from genedock.benchmark import augmented, independent_points
from genedock.diagnostics import ARMS
from genedock.diagnostics.analysis import _trimmed, collect, describe, predict
from genedock.diagnostics.folds import Evaluation, fold, prepare
from genedock.diagnostics.refits import estimates, report
from genedock.engine import ridge
from genedock.metrics import pairs
from genedock.network import kernel
from genedock.series.analysis import bind_cache, operators
from genedock.studies.analysis import ProjectStudy
from test_workflow import fixture


class DiagnosticFolds(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g, cls.c, _, _ = fixture()
        cls.ops = operators(cls.g)

    def setUp(self):
        self.enterContext(threadpool_limits(limits=1))
        self.study = ProjectStudy(self.c, self.g)

    def test_matches_original_forward_projection_and_scores(self):
        old = self.study.prepare()
        for held in old.sites:
            reference = old.fold([held], verify=True)
            f = fold(self.study, self.ops, [held])
            test, mixed, scores, measures = predict(self.study, self.ops, held)
            np.testing.assert_array_equal(test, ~reference.train)
            np.testing.assert_array_equal(mixed, reference.mixed[test])
            np.testing.assert_array_equal(measures["rare"], reference.rare[test])
            np.testing.assert_allclose(f.anchor, reference.kernels["anchor"])
            np.testing.assert_allclose(f.graph, reference.blocks["graph"], atol=1e-10, rtol=0)
            self.assertEqual(set(scores), set(ARMS))
            for arm in ORIGINAL:
                prior = augmented(reference.kernels[arm], old.y, reference.train)
                np.testing.assert_allclose(scores[arm], prior, atol=1e-10, rtol=0)

    def test_no_arm_uses_held_out_outcomes(self):
        test, mixed, scores, _ = predict(self.study, self.ops, 2)
        labels = self.c.y.copy()
        labels[test] = 1 - labels[test]
        altered = ProjectStudy(replace(self.c, y=labels), self.g)
        other, mask, after, _ = predict(altered, self.ops, 2)
        np.testing.assert_array_equal(test, other)
        np.testing.assert_array_equal(mixed, mask)
        for arm in ARMS:
            np.testing.assert_array_equal(scores[arm], after[arm])

    def test_fallback_when_no_pathways_are_represented(self):
        graph = replace(self.g, membership=sparse.csr_matrix(self.g.membership.shape))
        study = ProjectStudy(self.c, graph)
        empty = tuple(np.zeros_like(op) for op in self.ops)
        _, _, scores, measures = predict(study, empty, 1)
        self.assertFalse(measures["path_any"].any())
        self.assertTrue(measures["diagonal_changed"].all())
        np.testing.assert_allclose(scores["direct"], scores["genes"])
        np.testing.assert_allclose(scores["raw_blend"], scores["hybrid"])
        for key in ("path", "path_diag", "graph", "graph_diag", "physical", "dependency"):
            np.testing.assert_allclose(scores[key], scores["anchor"])

    def test_all_held_out_rare_features_are_unseen(self):
        # Retain the common block and one unique feature per participant.
        x = self.c.x.copy()
        x.data[x.indices >= 12 + x.shape[0]] = 0
        x.eliminate_zeros()
        study = ProjectStudy(replace(self.c, x=x), self.g)
        _, _, scores, measures = predict(study, self.ops, 3)
        np.testing.assert_array_equal(measures["novelty"], 1)
        self.assertFalse(measures["exact_any"].any())
        self.assertGreater(measures["graph_contact"].mean(), 0)
        np.testing.assert_allclose(scores["seen"], scores["fit_only"], atol=1e-12)

    def test_trim_keeps_original_evaluation_rows_and_uses_fixed_kernels(self):
        held = 3
        f = fold(self.study, self.ops, [held])
        test, _, scores, _ = predict(self.study, self.ops, held)
        i = max(np.flatnonzero(f.train), key=self.study.burden.__getitem__)
        keep = np.arange(len(test)) != i
        self.assertTrue(i < np.flatnonzero(test)[0])
        for key, k in (("anchor", f.anchor), ("path", f.anchor + f.path),
                       ("graph", f.anchor + f.graph)):
            expected = augmented(k[np.ix_(keep, keep)], self.study.y[keep], f.train[keep])
            np.testing.assert_allclose(scores["trim_" + key], expected, atol=1e-10, rtol=0)
        original = np.array([False, True, True, False, True])
        result = _trimmed(original, np.array([1000, 11, 11, 1000, 8]))
        np.testing.assert_array_equal(result, [False, False, True, False, True])
        np.testing.assert_array_equal(original, [False, True, True, False, True])

    def test_transfer_keeps_target_labels_separate_and_checks_overlap(self):
        def source(label, tag, sites):
            return SimpleNamespace(people={tag: (sites, 0)}, cohort=lambda g: label)

        a = source(self.c, "source", "one")
        b = source(self.c, "target", "two")
        with patch("genedock.diagnostics.folds.read_selection", side_effect=[a, b]):
            ev = prepare("COAD_READ", None, self.g)
        self.assertEqual(ev.held, (1,))
        self.assertEqual(ev.target.sum(), len(self.c.y))
        self.assertTrue((ev.study.y[ev.target] == 0).all())
        np.testing.assert_array_equal(ev.y, self.c.y)
        np.testing.assert_array_equal(ev.sites, self.c.site)
        mixed, scores, _ = collect(ev, self.ops)
        self.assertTrue(mixed.all())
        self.assertTrue(all(v.shape == ev.y.shape for v in scores.values()))
        for bad in (a, source(self.c, "other", "one")):
            with patch("genedock.diagnostics.folds.read_selection", side_effect=[a, bad]):
                with self.assertRaisesRegex(ValueError, "overlap"):
                    prepare("COAD_READ", None, self.g)

    def test_coverage_counts_distinct_paired_people_only(self):
        # The single-class site cannot contribute pairs, even with mixed profiles.
        s = self.study.s
        y = self.study.y.copy()
        y[s == 4] = 1
        ev = Evaluation(self.study, tuple(self.study.sites), np.ones(len(y), bool), y, s)
        mask = np.ones(len(y), bool)
        mask[0] = False
        a, b, groups = pairs(y, s, mask)
        ids = np.unique(np.r_[a, b])
        sample = dict(people=int(mask.sum()), paired_people=len(ids),
                      pairs=len(a), informative_sites=len(np.unique(groups)))
        ref = dict(sample=sample, models={k: {"points": len(a)} for k in ORIGINAL})
        scores = {k: y.astype(float) for k in ARMS}
        rare = np.arange(1, len(y) + 1)
        with patch("genedock.diagnostics.analysis.collect",
                   return_value=(mask, scores, {"rare": rare})):
            obj = describe("OV", ev, self.ops, ref)
            self.assertEqual(obj["coverage"]["rare"], round(float(rare[ids].mean()), 7))
            sample["pairs"] += 1
            with self.assertRaisesRegex(ValueError, "population drift"):
                describe("OV", ev, self.ops, ref)

    def test_refits_agree_with_rebuilding_after_deletion(self):
        # Non-contiguous site identifiers with enough support for two omissions.
        sites = 2 * (np.arange(len(self.c.y)) % 7) + 1
        study = ProjectStudy(replace(self.c, site=sites), self.g)
        actual = estimates(study, self.ops)
        expected = []
        for gone in study.sites:
            keep = sites != gone
            c = replace(self.c, x=self.c.x[keep], site=sites[keep],
                        y=self.c.y[keep], loss=self.c.loss[keep])
            smaller = bind_cache(ProjectStudy(c, self.g), self.ops)
            pred = np.zeros((2, len(c.y)))
            for held in smaller.sites:
                f = smaller.fold([held])
                path = kernel(smaller.x.multiply(
                    smaller.c.x[f.train].getnnz(axis=0) * 100 < f.train.sum()
                ) @ self.g.membership)
                pred[0, ~f.train] = ridge(f.kernels["graph"], c.y, f.train)
                pred[1, ~f.train] = ridge(f.kernels["anchor"] + path, c.y, f.train)
            mask = smaller.mixed[10]
            hits, total = independent_points(c.y[mask], c.site[mask], pred[0, mask])
            base, _ = independent_points(c.y[mask], c.site[mask], pred[1, mask])
            expected.append((hits - base) / total)
        np.testing.assert_array_equal(actual, expected)
        summary = report(actual, len(study.sites), 0.0)
        self.assertEqual(summary["supported"], 7)
        self.assertEqual(len(summary["interval"]), 2)
        self.assertEqual(summary["positive"], sum(x > 0 for x in expected))

    def test_partial_refits_have_no_interval_or_range(self):
        # Paired exclusions with 39 + 29 cases leave only 92 in training.
        sites = np.repeat([1, 3, 4, 5, 6, 8], [39, 29, 29, 29, 19, 15])
        study = ProjectStudy(replace(self.c, site=sites), self.g)
        values = estimates(study, self.ops)
        self.assertEqual(report(values, 6, 0), dict(supported=2, total=6, interval=None,
                                                     limits=None, positive=None))
        self.assertEqual(estimates(self.study, self.ops), [])
        self.assertIsNone(report(None, 0, 0))
