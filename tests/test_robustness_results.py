"""Tests of matched scores, coverage, source choices and frozen arithmetic."""
import copy
import csv
import unittest

from genedock.robustness.results import frozen, tables, validate, verify


class Reconciliation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original = frozen()

    def bad(self, code, path, value):
        data = copy.deepcopy(self.original)
        row = data[code]
        names = path.split(".")
        for key in names[:-1]:
            row = row[key]
        row[names[-1]] = value
        with self.assertRaises(ValueError, msg=path):
            validate(data)

    def test_previous_benchmarks_and_outputs(self):
        self.assertEqual(verify(), 7)
        rows = tables(self.original)
        expected = {"scores":136,"comparisons":80,"coverage":8,"choices":32,"diagnostics":16}
        for k,n in expected.items():
            self.assertEqual(len(list(csv.DictReader(rows[k+".csv"].splitlines()))), n)

    def test_coverage_must_match_fallback(self):
        self.bad("PAAD","status","supported")
        self.bad("PAAD","models.guarded.largest",1)
        self.bad("OV","choices.guarded.pairs_changed",0)
        self.bad("LUAD","supported_pairs",0)
        self.bad("OV","diagnostics.anchor.worse",0)
        self.bad("COAD","diagnostics.reference.outer_delta",0.01)

    def test_scores_and_site_sensitivity(self):
        self.bad("COAD","differences.guarded_adaptive.delta",0.0)
        self.bad("OV","differences.adaptive_reference.omit",[0,0])
        self.bad("OV","differences.restricted_anchor.gained",0)
        self.bad("LUAD","models.guarded.auc",float("nan"))
        self.bad("PRAD","largest_pairs",1)
        self.bad("COAD","choices.adaptive.network_pairs",False)
        self.bad("OV","models.anchor.points",1281.2)

    def test_transfer_and_pooled_information_cannot_be_invented(self):
        self.bad("CPTAC_PAAD","sites",5)
        self.bad("CPTAC_LUAD","differences.adaptive_reference.equal",0)
        self.bad("CPTAC_PAAD","source.guarded","physical")
        self.bad("COAD_READ","source.restricted","graph")
        self.bad("COAD_READ","decisions",2)

    def test_colon_weighting_reverses_small_improvement(self):
        co = self.original["COAD"]
        self.assertGreater(co["differences"]["restricted_adaptive"]["delta"],0)
        self.assertLess(co["differences"]["restricted_adaptive"]["equal"],0)
        self.assertEqual(co["diagnostics"]["anchor"]["tested_pairs"],966)
        for x in self.original.values():
            for policy in ("guarded","restricted"):
                self.assertLessEqual(x["models"][policy]["points"],x["models"]["reference"]["points"])
