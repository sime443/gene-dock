"""Independent toy checks of site weighting and reassignment of held-out scores."""

import unittest

import numpy as np

from genedock import rng
from genedock.diagnostics.stability import changes, shuffle
from genedock.metrics import compare


class Stability(unittest.TestCase):
    def setUp(self):
        # Three informative sites, a single-class site and two excluded rows.
        self.site = np.repeat([0, 1, 2, 3, 4], [12, 6, 4, 4, 2])
        self.y = np.arange(len(self.site)) % 2
        self.y[self.site == 3] = 0
        self.mixed = self.site != 4
        self.yes = self.y.astype(float)
        self.zero = np.zeros(len(self.site))
        self.count = np.ones(len(self.site))

    def test_half_points_and_leave_site_range(self):
        # A tie becomes a win for 36 pairs, a loss for 9, unchanged for 4.
        x = np.choose(self.site, (self.yes, -self.yes, self.zero, self.zero, self.zero))
        scores = {"a": x, "b": self.zero}
        r = changes(self.y, self.site, self.mixed, scores, {"ab": ("a", "b")})["ab"]
        self.assertEqual((r["gained"], r["lost"]), (18.0, 4.5))
        self.assertAlmostEqual(r["delta"], 13.5 / 49)
        self.assertEqual(r["equal"], 0)
        self.assertAlmostEqual(r["omit"][0], -4.5 / 13)
        self.assertAlmostEqual(r["omit"][1], 18 / 40)

    def test_bootstrap_matches_frozen_engine(self):
        scores = {"a": np.cos(self.site + self.yes),
                  "b": -self.yes, "c": self.zero}
        contrasts = {"ab": ("a", "b"), "bc": ("b", "c"), "ca": ("c", "a")}
        expected = compare(self.y, self.site, self.mixed, scores, contrasts)
        got = changes(self.y, self.site, self.mixed, scores, contrasts)
        for key, row in got.items():
            ref = expected["contrasts"][key]
            self.assertEqual(row["delta"], ref["delta"])
            self.assertEqual(row["equal"], ref["equal_delta"])
            self.assertEqual(row["fixed"], ref["fixed_95"].tolist())
            self.assertEqual(row["gained"] - row["lost"], ref["net_points"])
            self.assertGreaterEqual(min(row["gained"], row["lost"]), 0)

    def test_ignore_nonpaired_and_excluded(self):
        params = (self.y, self.site, self.mixed)
        before = shuffle(*params, self.count, self.yes, self.zero, 7)
        self.assertEqual(before["movable"], 22)
        self.assertEqual(before["observed"], 0.5)
        self.yes[self.site > 2] = np.nan
        self.count[self.site > 2] = np.nan
        self.assertEqual(shuffle(*params, self.count, self.yes, self.zero, 7), before)
        self.assertTrue(0 < before["mean_moved"] < 22)

    def test_bands_do_not_exchange_across_boundaries_or_sites(self):
        # Within each band and site the graph contribution is constant.
        # Swapping whole scores would erase the within-band order.
        rare = np.tile([1, 4, 5, 9, 10, 19, 20, 49, 50, 80], 3)[:len(self.site)]
        band = np.tile(np.repeat(np.arange(5), 2), 3)[:len(self.site)]
        extra = band * 10 + self.site * 100
        r = shuffle(self.y, self.site, self.mixed, rare, self.yes + extra, self.yes, 3)
        self.assertEqual(r["movable"], 22)
        self.assertEqual(r["at_least"], 999)
        self.assertEqual(r["low"], r["observed"])
        self.assertEqual(r["high"], r["observed"])

    def test_degenerate_no_movable_rows(self):
        site = np.repeat(np.arange(5), 4)
        y = np.arange(len(site)) % 2
        r = shuffle(y, site, site >= 0, np.tile([1, 5, 10, 20], 5), y, -y, 0)
        self.assertEqual(r, dict(movable=0, mean_moved=0.0, observed=1.0, median=1.0,
                                 low=1.0, high=1.0, at_least=999))

    def test_shuffle_draws_and_recipient_scores(self):
        # Each site has one two-person block and two singletons. Rebuild the
        # distribution by explicit pair enumeration, preserving shared scores.
        site = np.repeat(np.arange(5), 4)
        y = np.arange(len(site)) % 2
        rare = np.tile([5, 9, 10, 50], 5)
        shared = np.tile([0., 1., 2., 3.], 5)
        full = shared + np.tile([2.25, -1.25, 0., 0.], 5)
        r = shuffle(y, site, site >= 0, rare, full, shared, 11)
        gen = rng(32, 11)
        expected = np.tile(full, (999, 1))
        moved = 0
        for start in range(0, 20, 4):
            who = np.arange(start, start + 2)
            order = gen.permuted(np.tile(who, (999, 1)), axis=1)
            moved += np.count_nonzero(order != who)
            expected[:, who] = shared[who] + (full - shared)[order]

        def points(score):
            return sum(float(score[i] > score[j]) for i in range(1, 20, 2)
                       for j in range(0, 20, 2) if site[i] == site[j])

        totals = np.array([points(p) for p in expected])
        q = np.quantile((totals - points(shared)) / 20, [0.025, 0.5, 0.975])
        self.assertEqual(r["movable"], 10)
        self.assertEqual(r["mean_moved"], moved / 999)
        self.assertEqual(r["observed"], (points(full) - points(shared)) / 20)
        self.assertEqual(r["at_least"], np.count_nonzero(totals >= points(full)))
        self.assertEqual([r["low"], r["median"], r["high"]], q.tolist())

    def test_reject_invalid_counts_and_nonfinite_paired_scores(self):
        for value in (0, -1, 2.5, np.nan):
            self.count[0] = value
            with self.assertRaises(ValueError):
                shuffle(self.y, self.site, self.mixed, self.count, self.yes, self.zero, 9)
        self.yes[0] = np.inf
        with self.assertRaises(ValueError):
            changes(self.y, self.site, self.mixed, {"a": self.yes}, {"aa": ("a", "a")})
