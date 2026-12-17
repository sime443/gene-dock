"""Small synthetic cohort and independent checks of V3.1 statistics."""

import unittest

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from genedock import ARMS
from genedock.cohort import Cohort
from genedock.series.analysis import (bind_cache, deletions, internal, operators,
                                      summarize, supported, transfer)
from genedock.series.selection import Selection
from genedock.studies.analysis import ProjectStudy, _predict
from test_workflow import fixture


def sample(c, prefix, count):
    people = {prefix + str(i): (prefix + str(s), int(y))
              for i, (s, y) in enumerate(zip(c.site[:count], c.y[:count]))}
    hits = {key: {str(g) for g in c.x.getrow(i).indices} for i, key in enumerate(people)}
    return Selection(people, hits, {"eligible": len(people)})


class SeriesAnalysis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g, cls.c, _, _ = fixture()
        cls.g.symbols.update({str(i): i for i in range(cls.c.x.shape[1])})
        cls.ops = operators(cls.g)

    def test_projection_matches_forward_walk_after_deletions(self):
        original = ProjectStudy(self.c, self.g).prepare()
        fast = bind_cache(ProjectStudy(self.c, self.g), self.ops)
        with threadpool_limits(limits=1):
            for omit in ([1], [0, 3]):
                left = original.fold(omit)
                right = fast.fold(omit, verify=True)
                for k in ARMS:
                    np.testing.assert_allclose(left.kernels[k], right.kernels[k], atol=1e-10, rtol=0)

    def test_refit_support_is_required(self):
        study = bind_cache(ProjectStudy(self.c, self.g), self.ops)
        with threadpool_limits(limits=1):
            scores = _predict(study)
            refits = deletions(study)
            # Removing two of five 32-person sites leaves 96 people in training.
            self.assertEqual(refits, [])
            report = summarize(study.y, study.s, study.mixed[10], scores, refits)
            self.assertIsNone(report["comparisons"]["direct_added"]["refit_95"])
            self.assertEqual(report["valid_deletions"], 0)

    def test_one_percent_boundary_and_complete_refits(self):
        for per_site in (25, 26, 35):
            n = 5 * per_site
            s = np.repeat(np.arange(5), per_site)
            y = np.arange(n) % 2
            x = sparse.hstack([np.ones((n, 1)), sparse.eye(n)], format="csr")
            c = Cohort(x, y, s, np.zeros(n))
            if per_site == 25:
                with self.assertRaisesRegex(ValueError, "rare features"):
                    ProjectStudy(c, self.g)
                continue
            with threadpool_limits(limits=1):
                x = sparse.hstack([x, sparse.csr_matrix((n, self.c.x.shape[1]-x.shape[1]))],
                                  format="csr")
                c = Cohort(x, y, s, np.zeros(n))
                a = bind_cache(ProjectStudy(c, self.g), self.ops)
                refits = deletions(a)
                result = summarize(y, s, a.mixed[10], _predict(a), refits)
                self.assertEqual(len(refits), 5 if per_site == 35 else 0)
                self.assertEqual(result["comparisons"]["graph_added"]["refit_95"] is None,
                                 per_site == 26)

    def test_no_numeric_result_for_small_or_unmapped(self):
        for n, reason in ((114, "insufficient_training"), (20, "insufficient_sites")):
            r = internal(sample(self.c, "Q", n), self.g, self.ops)
            self.assertEqual(r["status"], reason)
            self.assertIsNone(r["result"])
        sel = sample(self.c, "Q", 160)
        sel.hits.clear()
        self.assertEqual(internal(sel, self.g, self.ops)["status"], "insufficient_sites")

    def test_transfer_does_not_use_target_labels_for_fitting(self):
        source = sample(self.c, "A", 160)
        target = sample(self.c, "B", 128)
        with threadpool_limits(limits=1):
            r1 = transfer(source, target, self.g, self.ops)["result"]
            target.people = {k: (s, 1 - y) for k, (s, y) in target.people.items()}
            r2 = transfer(source, target, self.g, self.ops)["result"]
        for arm in ARMS:
            self.assertAlmostEqual(r1["models"][arm]["auc"] + r2["models"][arm]["auc"],
                                   1, places=6)
        self.assertEqual(r1["sample"]["informative_sites"], 4)
        self.assertIsNone(r1["valid_deletions"])

    def test_transfer_requires_disjoint_participants_and_sites(self):
        source = sample(self.c, "A", 160)
        with self.assertRaisesRegex(ValueError, "Participant overlap"):
            transfer(source, source, self.g, self.ops)
        target = sample(self.c, "B", 128)
        target.people["B0"] = ("A1", 0)
        with self.assertRaisesRegex(ValueError, "site overlap"):
            transfer(source, target, self.g, self.ops)

    def test_concentration_and_independent_pair_counts(self):
        s = np.repeat([0, 1, 2], [20, 4, 4])
        y = np.arange(len(s)) % 2
        mask = np.ones(len(s), bool)
        self.assertTrue(supported(y, s, mask))
        self.assertFalse(supported(y, s, s != 1))
        self.assertFalse(supported(y, s, np.arange(len(s)) % 4 != 1))
        z = {"anchor": y * 0, "direct": np.where(s == 0, y, -y),
             "graph": -y, "diagonal": y * 0}
        r = summarize(y, s, mask, z)
        self.assertEqual(r["sample"]["pairs"], 108)
        self.assertAlmostEqual(r["sample"]["maximum_share"], 100 / 108)
        self.assertGreater(r["comparisons"]["direct_added"]["delta"], 0)
        self.assertLess(r["comparisons"]["direct_added"]["equal"], 0)
        self.assertEqual(r["comparisons"]["direct_added"]["omitted"][0], -.5)
