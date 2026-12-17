"""V3.7 decision regressions with synthetic rankings and no external studies."""

from fractions import Fraction
from itertools import permutations, product
import math
from types import SimpleNamespace
import unittest

import numpy as np

from genedock.studies.inference import site_interval, site_intervals
from genedock.studies.validation import _summarize
from genedock.validation import _document, assess, simulation_warning


def ranking(gains, *, legacy=False, names=None):
    """Each fictional site has 100 paired rankings and a fixed integer gain."""
    site = np.repeat(np.arange(len(gains)) if names is None else names, 20)
    labels = np.tile([1]*10 + [0]*10, len(gains))
    target = SimpleNamespace(y=labels, site=site, burden=np.ones_like(labels))
    baseline = np.tile([-0.5]*10 + list(range(10)), len(gains))
    comparison = []
    for gain in gains:
        low, extra = divmod(gain, 10)
        comparison.extend([low - 0.5]*(10 - extra) + [low + 0.5]*extra + list(range(10)))
    scores = dict(anchor=baseline, genes=baseline, physical=baseline, gene_physical=np.array(comparison))
    return _summarize(target, np.ones_like(labels, dtype=bool), scores, legacy=legacy)


class InferenceTests(unittest.TestCase):
    def test_all_720_site_orders_keep_the_same_summary_and_decision(self):
        example = [19, 13, 1, 2, 7, 10]
        original = ranking(example)
        self.assertEqual(original["resampling"]["draws"], 46656)
        self.assertEqual(original["resampling"]["method"], "exact")
        self.assertIsNone(simulation_warning(original["resampling"], .10))
        self.assertEqual(original["differences"]["primary"]["fixed"], [23/600, 82/600])
        self.assertEqual(original["resampling"]["width"], "59/600")
        for order in permutations(range(6)):
            result = ranking(example, names=order)
            self.assertEqual(result, original)
            self.assertTrue(all(assess(result, .01, .10).values()))

    def test_small_unequal_sites_match_all_ordered_resamples(self):
        for n in range(3, 7):
            pair_counts = np.array([16, 71, 45, 1, 4, 82])[:n]
            gains = np.array([-1.5, 17, 0, 1, 4, -20.5])[:n]
            draws = np.array(list(product(range(n), repeat=n)))
            expected = np.quantile(gains[draws].sum(1) / pair_counts[draws].sum(1), [.025, .975])
            np.testing.assert_allclose(site_interval(pair_counts, gains), expected, atol=1e-14, rtol=0)
            self.assertEqual(site_interval(pair_counts, gains), site_interval(pair_counts[::-1], gains[::-1]))

    def test_larger_studies_and_legacy_plans_keep_canonical_draws(self):
        for gains, legacy in (([19, 13, 1, 2, 7, 10, 15], False), ([19, 13, 1, 2, 7, 10], True)):
            result = ranking(gains, legacy=legacy)
            self.assertEqual(result, ranking(gains, names=list(range(len(gains)))[::-1], legacy=legacy))
            info = result["resampling"]
            self.assertEqual((info["method"], info["draws"]), ("monte_carlo", 10_000))
            limits = list(map(Fraction, info["rank_sensitivity"]["widths"]))
            self.assertLess(limits[0], limits[1])
            cap = float(sum(limits) / 2)
            warning = simulation_warning(info, cap)
            self.assertTrue(warning["borderline"] and warning["precision_sensitive"])
            html = _document(result, assess(result, .01, cap), .01, cap, False,
                             "3.4" if legacy else "3.7")
            self.assertIn("Borderline simulation result", html)
            self.assertIn("10,000 simulated site resamples", html)
            self.assertFalse(simulation_warning(info, .5)["borderline"])

    def test_shared_site_draws_for_multiple_contrasts(self):
        n = np.array([16, 16, 20, 7, 1, 85, 12, 70])
        nets = dict(a=np.array([1, 1, 3, 2, 0, 15, 1, 6]), b=np.array([2, 1, -3, 2, 0, 5, 0, -4]))
        limits, info = site_intervals(n, nets)
        for seed in range(8):
            perm = np.random.default_rng(seed).permutation(len(n))
            alternative = site_intervals(n[perm], {k:v[perm] for k,v in nets.items()})
            self.assertEqual(alternative, (limits, info))
        self.assertEqual(site_interval(n, nets["a"]), limits["a"])
        self.assertEqual(site_interval(n.astype(np.int8), nets["a"]), limits["a"])

    def test_decimal_boundary_and_its_immediate_neighbours(self):
        legacy = ranking([3, 5, 7], legacy=True)
        self.assertEqual(legacy["differences"]["primary"]["fixed"], [.03, .07])
        self.assertEqual(legacy["resampling"]["width"], "1/25")
        for result in (legacy, {"differences": legacy["differences"]}):
            self.assertTrue(all(assess(result, .05, .04).values()))
            self.assertFalse(assess(result, .05, math.nextafter(.04, 0))["precision"])
            self.assertTrue(assess(result, .05, math.nextafter(.04, 1))["precision"])
            self.assertFalse(assess(result, math.nextafter(.05, 1), .04)["minimum_gain"])

    def test_rank_sensitivity_tracks_strict_positivity_separately(self):
        info = dict(rank_sensitivity=dict(lower_limits=["0", "1/100"], widths=["1/25","1/25"]))
        warning = simulation_warning(info, .04)
        self.assertTrue(warning["interval_above_zero_sensitive"])
        self.assertFalse(warning["precision_sensitive"])
        self.assertTrue(warning["borderline"])

    def test_decimal_rounding_cannot_change_fraction_inputs(self):
        # These rounded endpoints subtract to a width just above 0.04.
        info = dict(primary="primary", lower="1/3", upper="28/75",
                    width="1/25", gain="9/25")
        d = dict(delta=.36, fixed=[1/3,28/75], equal=.01, omit=[.01, .2])
        result = dict(resampling=info, differences=dict(primary=d))
        self.assertTrue(all(assess(result, .36, .04).values()))
        info["width"] = "1/26"
        with self.assertRaises(ValueError):
            assess(result, .36, .04)

    def test_reject_bad_support_and_fractional_points(self):
        for counts, net in (([1, 2], [1, 1]), ([1, 2, 0], [1, 1, 0]),
                            ([1, 2, 3], [1, 1, 4]), ([1, 2, 3], [1, .1, 2]),
                            ([1, 2, 3], [1, float("nan"), 2])):
            with self.assertRaises(ValueError):
                site_interval(counts, net)


if __name__ == "__main__":
    unittest.main()
