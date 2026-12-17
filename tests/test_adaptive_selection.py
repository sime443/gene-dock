"""Synthetic checks for the adaptive study and its graph controls."""

from dataclasses import replace
import unittest
from unittest.mock import patch

import numpy as np
from threadpoolctl import threadpool_limits

from genedock import rng
from genedock.adaptive import ARMS, DRAWS, controls, selection
from genedock.diagnostics.folds import Evaluation, fold
from genedock.metrics import panel
from genedock.network import Layer
from genedock.series.analysis import operators
from genedock.studies.analysis import ProjectStudy
from test_workflow import fixture


class SelectionRule(unittest.TestCase):
    def setUp(self):
        # A tied anchor earns half of the 64, 16 and 16 pairs respectively.
        self.s = np.repeat(np.arange(3), [16, 8, 8])
        self.y = np.arange(len(self.s)) % 2
        self.use = np.ones(len(self.s), bool)
        self.scores = {arm: np.zeros(len(self.s)) for arm in ARMS}

    def choose(self):
        return selection.choose(self.y, self.s, self.use, self.scores)

    def test_both_weightings_must_improve_strictly(self):
        # The first arm improves only pair weighting. The second reverses that.
        self.scores["genes"] = self.y * np.where(self.s == 0, 1, -1)
        self.scores["path"] = -self.scores["genes"]
        # Tied on equal-site score, better on pair score.
        self.scores["physical"] = self.y * (1 - self.s)
        # Tied on pair score, better on equal-site score (1/4, 1, 1).
        self.scores["graph"] = self.y * np.where(np.arange(len(self.s)) < 12, -1, 1)
        self.assertEqual(self.choose(), ("anchor", "anchor", True))

    def test_exact_ties_follow_candidate_order_and_respect_menu(self):
        # The two small sites have equal pair counts. Exchanging them produces
        # exactly the same objective, even with half-credit for tied predictions.
        self.scores["path"] = self.y * (self.s != 1)
        self.scores["genes"] = self.y * (self.s != 2)
        self.assertEqual(self.choose(), ("genes", "genes", True))
        self.scores["squared"] = self.y
        self.scores["physical"] = self.y
        self.assertEqual(self.choose(), ("genes", "physical", True))

    def test_mean_objective_can_prefer_lower_pair_weighted_score(self):
        # Direct wins 80/96 pairs across site scores (1, 1/2, 1/2).
        # Graph wins 72/96 across (5/8, 1, 1) and has the larger mean.
        self.scores["direct"] = self.y * (self.s == 0)
        self.scores["graph"] = self.y * np.where(np.arange(len(self.s)) < 6, -1, 1)
        self.assertEqual(self.choose(), ("direct", "graph", True))

    def test_insufficient_sites_or_people_prevent_selection(self):
        self.scores["graph"] = self.y
        self.use = self.s != 2
        self.assertEqual(self.choose(), selection.FALLBACK)
        self.use = (self.s != 0) | (np.arange(len(self.s)) < 2)
        self.assertEqual(self.choose(), selection.FALLBACK)

    def test_missing_predictions_rejected_only_on_selected_rows(self):
        self.scores["graph"][0] = np.nan
        with self.assertRaisesRegex(ValueError, "Missing inner score"):
            self.choose()
        self.use[0] = False
        self.assertEqual(self.choose(), ("anchor", "anchor", True))


class AdaptiveFolds(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.graph, cls.original, _, _ = fixture()
        cls.ops = operators(cls.graph)
        # Irregular and interleaved sites leave >100 people after two exclusions.
        site = (np.arange(len(cls.original.y)) % 7) * 3 + 1
        cls.c = replace(cls.original, site=site)

    def setUp(self):
        self.enterContext(threadpool_limits(limits=1))
        self.study = ProjectStudy(self.c, self.graph)
        self.ev = Evaluation(self.study, tuple(self.study.sites),
                             np.ones(len(self.c.y), bool), self.c.y, self.c.site)

    def test_inner_predictions_equal_rebuild_without_outer_site(self):
        with patch.object(selection, "choose", wraps=selection.choose) as capture:
            choices = selection.nested(self.study, self.ops)
        self.assertEqual(capture.call_count, len(self.study.sites))
        i = 2
        held = self.study.sites[i]
        keep = self.c.site != held
        reduced = replace(self.c, x=self.c.x[keep], y=self.c.y[keep],
                          site=self.c.site[keep], loss=self.c.loss[keep])
        inner = ProjectStudy(reduced, self.graph)
        y, site, mask, observed = capture.call_args_list[i].args
        np.testing.assert_array_equal(y, inner.y)
        np.testing.assert_array_equal(site, inner.s)
        np.testing.assert_array_equal(mask, inner.mixed[10])
        expected = {arm: np.full(len(y), np.nan) for arm in ARMS}
        for valid in inner.sites:
            f = fold(inner, self.ops, [valid])
            for arm, values in selection.fit(f, inner.y).items():
                expected[arm][~f.train] = values
        for arm in ARMS:
            np.testing.assert_allclose(observed[arm], expected[arm], atol=1e-11, rtol=0)
        self.assertEqual(choices[held], selection.choose(y, site, mask, expected))
        self.assertTrue(choices[held][2])

    def test_outer_labels_cannot_change_their_choice_or_predictions(self):
        held = self.study.sites[-1]
        labels = self.c.y.copy()
        labels[self.c.site == held] ^= 1
        changed = ProjectStudy(replace(self.c, y=labels), self.graph)
        before = selection.nested(self.study, self.ops)[held]
        after = selection.nested(changed, self.ops)[held]
        self.assertEqual(before, after)
        self.assertTrue(before[2])
        left = selection.fit(fold(self.study, self.ops, [held]), self.study.y)
        right = selection.fit(fold(changed, self.ops, [held]), changed.y)
        for key in ARMS:
            np.testing.assert_array_equal(left[key], right[key])

    def test_every_required_training_fold_must_support_rare_features(self):
        # In the original five-site layout double exclusion leaves 96 people.
        study = ProjectStudy(self.original, self.graph)
        self.assertEqual(selection.nested(study, self.ops),
                         dict.fromkeys(study.sites, selection.FALLBACK))
        sizes = [39, 29, 29, 29, 19, 15]
        study = ProjectStudy(replace(self.c, site=np.repeat(np.arange(6), sizes)), self.graph)
        decisions = selection.nested(study, self.ops)
        self.assertEqual([decisions[i][2] for i in range(6)], [False] * 4 + [True] * 2)

    def test_squared_cosine_and_exact_gene_mixtures(self):
        f = fold(self.study, self.ops, [self.study.sites[0]])
        terms = dict(selection.additions(f))
        self.assertEqual(tuple(terms), ARMS)
        for name, layer in (("hybrid", "graph"), ("gene_physical", "physical"),
                            ("gene_dependency", "dependency"), ("gene_squared", "squared")):
            np.testing.assert_allclose(terms[name], .5 * (terms["genes"] + terms[layer]))
        squared = terms["squared"]
        np.testing.assert_allclose(squared, np.square(terms["graph"]))
        np.testing.assert_allclose(squared.diagonal(), terms["graph"].diagonal())
        self.assertLessEqual(np.max(squared - terms["graph"]), 1e-12)
        self.assertTrue(np.any(terms["graph"] - squared > .01))
        self.assertGreaterEqual(np.linalg.eigvalsh(squared).min(), -1e-10)

    def test_cached_control_matches_fixed_graph_and_rejects_missing_split(self):
        prepared = controls.blocks(self.ev)
        actual = controls.fixed(self.ev, prepared, self.ops)
        predicted = np.full(len(self.study.y), np.nan)
        for held in self.study.sites:
            f = fold(self.study, self.ops, [held])
            predicted[~f.train] = selection.fit(f, self.study.y)["graph"]
        info, ranks, _, _ = panel(self.c.y, self.c.site, self.study.mixed[10],
                                  {"graph": predicted})
        self.assertEqual(actual["points"], ranks["graph"]["points"])
        self.assertEqual(actual["pairs"], info["pairs"])
        self.assertAlmostEqual(actual["equal"], ranks["graph"]["equal_site"], places=6)
        with self.assertRaisesRegex(ValueError, "Incomplete control splits"):
            controls.blocks(replace(self.ev, held=self.ev.held[:-1]))

    def test_trial_uses_the_same_relabelled_graph_for_all_projects(self):
        evaluations = dict.fromkeys(controls.CODES, self.ev)
        cache = dict.fromkeys(controls.CODES, controls.blocks(self.ev))
        with patch.object(controls, "operators", wraps=operators) as build:
            first = controls.trial(self.graph, evaluations, cache, 1)
            self.assertEqual(build.call_count, 1)
        self.assertEqual(first, controls.trial(self.graph, evaluations, cache, 1))
        self.assertTrue(all(value == first["scores"]["LUAD"] for value in first["scores"].values()))
        for k in (True, 0, DRAWS + 1):
            with self.assertRaisesRegex(ValueError, "Invalid control draw"):
                controls.trial(self.graph, evaluations, cache, k)


class DegreeControls(unittest.TestCase):
    def test_isolates_exact_degrees_weights_and_seed_streams(self):
        # Indices 0..9 form a chain with distinguishable edge weights.
        layer = Layer(13, np.arange(9), np.arange(1, 10), np.arange(1., 10.))
        first, meta = controls.relabel(layer, rng(33, 1, 0))
        repeat, _ = controls.relabel(layer, rng(33, 1, 0))
        np.testing.assert_array_equal(first.a, repeat.a)
        np.testing.assert_array_equal(first.b, repeat.b)
        np.testing.assert_array_equal(first.w, layer.w)
        self.assertEqual(meta["active"], 10)
        self.assertTrue(0 < meta["moved"] <= 10)
        self.assertTrue((first.a < first.b).all())
        np.testing.assert_array_equal(np.bincount(np.r_[first.a, first.b], minlength=13),
                                      [1] + [2] * 8 + [1] + [0] * 3)
        for draw, stream in ((2, 0), (1, 1)):
            other, _ = controls.relabel(layer, rng(33, draw, stream))
            self.assertFalse(np.array_equal(np.r_[first.a, first.b], np.r_[other.a, other.b]))
        # Consecutive original edges share exactly one vertex after relabelling.
        edges = [set(pair) for pair in zip(first.a, first.b, strict=True)]
        for i, edge in enumerate(edges):
            for j in range(i):
                self.assertEqual(len(edge & edges[j]), int(i - j == 1))
