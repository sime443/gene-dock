"""Independent checks of inner-site selection on fictional data only."""

from dataclasses import replace
from fractions import Fraction
import unittest
from unittest.mock import patch

import numpy as np
from threadpoolctl import threadpool_limits

from genedock.adaptive import ARMS, selection
from genedock.robustness import policies
from genedock.series.analysis import operators
from genedock.studies.analysis import ProjectStudy
from test_workflow import fixture


def direct_margins(y, site, mask, candidate, comparator):
    """Enumerate each pair and rescore each omission with rational arithmetic."""
    def credit(v, i, j):
        d = v[i] - v[j]
        return Fraction(1, 2) if abs(d) <= 1e-12 else int(d > 0)

    groups = []
    for key in set(site[mask]):
        rows = np.flatnonzero(mask & (site == key))
        gains = [credit(candidate, i, j) - credit(comparator, i, j)
                 for i in rows if y[i] for j in rows if not y[j]]
        if gains:
            groups.append((sum(gains, Fraction()), len(gains)))

    def both(kept):
        return (sum(g for g, _ in kept) / sum(n for _, n in kept),
                sum(g / n for g, n in kept) / len(kept))

    drops = [both(groups[:i] + groups[i+1:]) for i in range(len(groups))]
    return (*both(groups), min(x for x, _ in drops), min(x for _, x in drops))


class SiteStability(unittest.TestCase):
    def setUp(self):
        # Each site has equal class counts. The sites contribute 64, 16 and 16 pairs.
        self.s = np.repeat([3, 19, 27], [16, 8, 8])
        self.y = np.arange(len(self.s)) % 2
        self.mask = np.ones(len(self.s), dtype=bool)
        self.scores = {k: np.zeros(len(self.s)) for k in ARMS}

    def assign(self, name, counts):
        """Give a signed subset of each site's positive rows a non-zero score."""
        v = self.scores[name]
        v.fill(0)
        for key, count in zip(np.unique(self.s), counts, strict=True):
            rows = np.flatnonzero((self.s == key) & (self.y == 1))
            v[rows[:abs(count)]] = np.sign(count)

    def decide(self):
        return policies.decide(self.y, self.s, self.mask, self.scores)

    def test_one_weighting_can_tie_while_the_other_remains_strictly_positive(self):
        for counts, tied, positive in [((-2, 4, 4), 2, 3), ((4, -2, 4), 3, 2)]:
            with self.subTest(counts=counts):
                self.assign("physical", counts)
                d = self.decide()
                self.assertEqual(d.adaptive, "physical")
                self.assertGreater(min(d.baseline_margin[:2]), 0)
                self.assertEqual(d.baseline_margin[tied], 0)
                self.assertGreater(d.baseline_margin[positive], 0)
                self.assertEqual((d.guarded, d.restricted), ("anchor", "anchor"))

    def test_only_one_site_improves_on_the_reference(self):
        self.assign("genes", (8, 4, 0))
        self.assign("graph", (8, 4, 4))
        d = self.decide()
        self.assertEqual((d.reference, d.adaptive), ("genes", "graph"))
        self.assertEqual((d.guarded, d.restricted), ("graph", "genes"))
        self.assertEqual(d.reference_margin[2:], (0, 0))

    def test_stability_against_reference_does_not_imply_stability_against_anchor(self):
        self.assign("direct", (6, 0, -2))
        self.assign("graph", (8, 2, -2))
        d = self.decide()
        self.assertEqual((d.reference, d.adaptive), ("direct", "graph"))
        self.assertEqual((d.guarded, d.restricted), ("anchor", "graph"))
        self.assertGreater(min(d.reference_margin), 0)

    def test_exact_cancellation_after_dropping_one_site(self):
        # A binary floating-point sum of 0.1, 0.2 and -0.3 can be positive.
        m = policies.margins([10] * 4, [2, 4, -6, 10])
        self.assertEqual(m, (Fraction(1, 8), Fraction(1, 8), 0, 0))

    def test_tie_tolerance_and_candidate_order(self):
        for arm in ("physical", "graph"):
            self.scores[arm] = 1e-12 * self.y
        d = self.decide()
        self.assertTrue(d.supported)
        self.assertEqual((d.adaptive, d.guarded, d.restricted), ("anchor",) * 3)
        for arm in ("physical", "graph"):
            self.scores[arm] = np.nextafter(1e-12, np.inf) * self.y
        d = self.decide()
        self.assertEqual((d.adaptive, d.guarded, d.restricted), ("physical",) * 3)

    def test_mask_and_single_class_sites_cannot_supply_missing_support(self):
        self.mask[(self.s == 19) & (self.y == 0)] = False
        self.assertEqual(self.decide(), policies.UNSUPPORTED)
        self.mask[:] = True
        self.mask[np.flatnonzero(self.y == 1)[:7]] = False
        self.assertEqual(self.decide(), policies.UNSUPPORTED)

    def test_independent_pairs_and_all_site_omissions(self):
        rng = np.random.default_rng(35)
        self.mask[[3, 6, 20]] = False
        for _ in range(24):
            for v in self.scores.values():
                v[:] = rng.integers(-2, 3, len(self.y))
                v[~self.mask] = np.nan
            d = self.decide()
            self.assertEqual((d.inner_sites, d.inner_pairs), (3, 49 + 12 + 16))
            for name, actual, chosen in (("anchor", d.baseline_margin, d.guarded),
                                         (d.reference, d.reference_margin, d.restricted)):
                expected = direct_margins(self.y, self.s, self.mask,
                                          self.scores[d.adaptive], self.scores[name])
                self.assertEqual(actual, tuple(map(float, expected)))
                self.assertEqual(chosen, d.adaptive if min(expected) > 0 else name)


class NestedDecisions(unittest.TestCase):
    def setUp(self):
        self.enterContext(threadpool_limits(limits=1))
        self.graph, self.cohort, _, _ = fixture()
        self.ops = operators(self.graph)

    def test_invalid_double_exclusions_skip_callback_and_return_typed_fallback(self):
        # Every double exclusion leaves 96 people and no eligible rare features.
        study = ProjectStudy(self.cohort, self.graph)
        with patch.object(policies, "decide", side_effect=AssertionError):
            self.assertEqual(policies.select(study, self.ops),
                             dict.fromkeys(study.sites, policies.UNSUPPORTED))

    def test_only_training_labels_enter_robust_decisions(self):
        c = replace(self.cohort, site=(np.arange(len(self.cohort.y)) % 7) * 5 + 1)
        study = ProjectStudy(c, self.graph)
        with patch.object(policies, "decide", wraps=policies.decide) as callback:
            first = policies.select(study, self.ops)
        original = selection.nested(study, self.ops)
        self.assertEqual(len(callback.call_args_list), len(study.sites))
        for site, call in zip(study.sites, callback.call_args_list, strict=True):
            y, sites, mask, scores = call.args
            rows = c.site != site
            np.testing.assert_array_equal(y, c.y[rows])
            np.testing.assert_array_equal(sites, c.site[rows])
            self.assertTrue(all(v.shape == mask.shape == y.shape for v in scores.values()))
            d = first[site]
            self.assertTrue(d.supported)
            self.assertEqual((d.reference, d.adaptive, d.supported), original[site])
        held = study.sites[2]
        labels = np.where(c.site == held, 1 - c.y, c.y)
        altered = ProjectStudy(replace(c, y=labels), self.graph)
        self.assertEqual(policies.select(altered, self.ops)[held], first[held])
