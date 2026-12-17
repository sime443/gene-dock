"""Synthetic cross-checks for site associations and their omission ranges."""

import math
import random
import unittest

from genedock.shift.stats import association


def independent_rho(x, y):
    """Count smaller minus larger neighbours to obtain doubled centred ranks."""
    def centred(values):
        return [sum((v > w) - (v < w) for w in values) for v in values]

    a, b = centred(x), centred(y)
    length = math.sqrt(sum(i*i for i in a) * sum(j*j for j in b))
    if length == 0:
        return None
    return round(sum(i*j for i, j in zip(a, b, strict=True)) / length, 7)


class SiteAssociation(unittest.TestCase):
    def test_five_complete_sites_and_signed_direction(self):
        gaps = [0, 1, 5, 6, 20]
        effects = [-1, -0.2, 0, 0.1, 1]
        for direction in (1, -1):
            result = association(gaps, [direction*x for x in effects])
            self.assertEqual(result, dict(n=5, rho=direction, low=direction,
                                          high=direction, omissions=5))

    def test_missing_values_excluded_at_pair_level(self):
        self.assertEqual(association([None, 1, 2, 3, 4, 5, 16], [1, 1, 1, 0, 0, -1, None]),
                         association([1, 2, 3, 4, 5], [1, 1, 0, 0, -1]))
        for n in range(5):
            self.assertEqual(association([None, *range(n)], [0, *([1, 0, 0, 1][:n])]),
                             dict(n=n, rho=None, low=None, high=None, omissions=0))
        self.assertEqual(association([], [])["n"], 0)

    def test_constant_inputs_and_partially_defined_omissions(self):
        for x, y in (([0]*6, [-1, 0, 1]*2), ([0, 1, 2]*2, [1]*6)):
            self.assertEqual(association(x, y),
                             dict(n=6, rho=None, low=None, high=None, omissions=0))
        # Removing either unique extreme makes one of the two axes constant.
        self.assertEqual(association([1, 0, 0, 0, 0], [0, 0, 0, 0, 1]),
                         dict(n=5, rho=-0.25, low=-0.3333333, high=-0.3333333, omissions=3))

    def test_ties_and_input_rounding(self):
        clean = association([1, 1, 2, 2, 3], [-1, 0, 0, 1, 1])
        self.assertEqual(clean["rho"], 0.8055556)
        perturbed = association([1 + 1e-12, 1, 2, 2 - 1e-12, 3], [-1, 0, 2e-12, 1, 1])
        self.assertEqual(perturbed, clean)

    def test_zero_association_still_gets_omission_checks(self):
        result = association([0, 1, 2, 3, 4], [-0.5, 1, 0, -1, 0.5])
        self.assertEqual(result["rho"], 0.0)
        self.assertEqual(math.copysign(1.0, result["rho"]), 1)
        self.assertEqual(result["omissions"], 5)
        self.assertLess(result["low"], 0)
        self.assertGreater(result["high"], 0)

    def test_reranking_matches_independent_tie_counts(self):
        rng = random.Random(361)
        for n in range(5, 13):
            for _ in range(8):
                x = [rng.randrange(4) for _ in range(n)]
                y = [rng.randrange(-3, 4) / 4 for _ in range(n)]
                full = independent_rho(x, y)
                removed = [independent_rho(x[:i] + x[i+1:], y[:i] + y[i+1:]) for i in range(n)]
                valid = [r for r in removed if r is not None]
                expected = dict(n=n, rho=full, low=min(valid, default=None),
                                high=max(valid, default=None), omissions=len(valid))
                self.assertEqual(association(x, y), expected)
                self.assertEqual(association(x[::-1], y[::-1]), expected)

    def test_invalid_values_rejected_before_pair_exclusion_or_rounding(self):
        bad = (True, False, "0.5", float("nan"), float("inf"), float("-inf"), 1j, 10**400)
        for gap in (*bad, -1e-15):
            with self.assertRaises(ValueError):
                association([gap], [None])
        for effect in (*bad, 1 + 1e-13, -1 - 1e-13):
            with self.assertRaises(ValueError):
                association([None], [effect])
        for x, y in (([], [None]), ([1, 2], [1])):
            with self.assertRaises(ValueError):
                association(x, y)
