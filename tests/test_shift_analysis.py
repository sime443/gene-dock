"""Fictional training sets, counterexamples and algebraic boundary cases."""
import copy
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse

from genedock.shift import ALL
from genedock.shift.__main__ import execute
from genedock.shift.analysis import decomposition, representation
from genedock.shift.clinical import _Counts
from genedock.shift.intake import by_outcome
from genedock.shift.results import (frozen, intake_counts, matches, mix_limit,
                                    tables, validate, verify)
from genedock.shift.local import run
from genedock.studies.synthetic import fixture
from genedock.studies.inputs import seal
from genedock.studies.workspace import write_new


class Overlap(unittest.TestCase):
    def test_one_percent_is_common_and_only_training_counts(self):
        train = np.zeros((200,4))
        train[:2,0] = 1
        train[4,1] = 1
        target = [[1,1,0,0],[1,1,1,0],[1,1,1,1],[1,0,0,1],[0,0,0,0]]
        _, mixed, support = representation(sparse.csr_matrix(train),sparse.csr_matrix(target))
        np.testing.assert_array_equal(mixed,[True,True,True,True,False])
        np.testing.assert_allclose(support,[1,.5,1/3,0,0])

    def test_zero_aggregate_gap_can_hide_opposite_effects(self):
        left = [(10,5),(20,-5),(0,0)]
        right = [(20,10),(10,-10),(0,0)]
        mix, within = decomposition(left,right)
        self.assertAlmostEqual(mix+within,0)
        self.assertNotEqual(mix,0)
        self.assertEqual(decomposition(right,left),(-mix,-within))

    def test_empty_stratum_on_one_side_is_unavailable(self):
        a = [(8,1),(0,0),(2,1)]
        self.assertEqual(decomposition(a,[(8,1),(1,1),(1,0)]),(None,None))
        self.assertEqual(decomposition(a,a),(0,0))
        with self.assertRaises(ValueError):
            decomposition(a,[(8,1),(1,1),(1,2),(0,0)])

    def test_total_variation_bound_when_one_band_dominates(self):
        for n in (1,4,10):
            r = dict(pairs=100,largest_pairs=75,strata={"both":{"pairs":100-n}})
            limit = mix_limit(r)
            self.assertGreaterEqual(limit,2*n/25)
            self.assertLess(limit-2*n/25,1e-7)
        self.assertIsNone(mix_limit({"largest_pairs":None}))

    def test_incomplete_call_records_keep_their_class(self):
        a = _Counts(allowed=8,known=6,eligible=4,classified_one=3,matched_one=2)
        b = _Counts(allowed=5,known=5,eligible=2,classified_one=2,matched_one=0)
        self.assertEqual(by_outcome([a,b]),dict(positive_known=5,positive_matched=2,
                         negative_known=6,negative_matched=4))
        a.matched_one = 8
        with self.assertRaises(ValueError):
            by_outcome([a,b])


class Published(unittest.TestCase):
    def test_file_and_row_counts(self):
        self.assertEqual(verify(),9)
        d = frozen()
        for name,rows in (("coverage",8),("profiles",11),("associations",216),
                          ("overlap",408),("contrasts",32)):
            self.assertEqual(len(list(csv.DictReader(tables(d)[name+".csv"].splitlines()))),rows)

    def test_no_silent_subset_or_shift_in_scores(self):
        cases = (("OV","any_shared_pairs",0),("OV","strata.both.points.genes",1),
                 ("OV","contrasts.adaptive_anchor.largest",0),
                 ("PRAD","profiles.target.missing_calls",.5),
                 ("PRAD","contrasts.adaptive_reference.within",.7),
                 ("CPTAC_LUAD","sites",5),("CPTAC_PAAD","contrasts.genes_anchor.equal",0),
                 ("LUAD","associations.adaptive_anchor.median_hits.rho",float("inf")),
                 ("PAAD","status","supported"))
        for code,path,value in cases:
            with self.subTest(key=path):
                d = frozen()
                row = d[code]
                *fields,last = path.split(".")
                for k in fields:
                    row = row[k]
                row[last] = value
                with self.assertRaises(ValueError):
                    validate(d)

    def test_match_loss_by_label_reconciles(self):
        d, roster = frozen(), intake_counts()
        before = copy.deepcopy(roster)
        matches(d,roster)
        self.assertEqual(before,roster)
        roster["OV"]["positive_matched"] -= 1
        with self.assertRaises(ValueError):
            matches(d,roster)

    def test_bound_rules_out_mix_alone_for_ovarian_comparison(self):
        r = frozen()["OV"]
        d = r["contrasts"]["adaptive_anchor"]
        self.assertIsNone(d["composition"])
        self.assertLess(mix_limit(r),abs(d["largest"]-d["rest"]))


class LocalStudy(unittest.TestCase):
    def test_synthetic_exports_and_privacy(self):
        out = run("COAD")
        self.assertIn("Fictional demonstration",out["index.html"])
        self.assertNotIn("<script",out["index.html"])
        receipt = json.loads(out["receipt.json"])
        self.assertEqual(receipt["mode"],"synthetic")
        for name,h in receipt["outputs"].items():
            self.assertEqual(hashlib.sha256(out[name].encode()).hexdigest(),h)
            self.assertNotIn("P000001",out[name])
        site_rows = list(csv.DictReader(out["sites.csv"].splitlines()))
        self.assertEqual(len(site_rows),8)
        self.assertEqual(sum(int(r["pairs"]) for r in site_rows),766)
        self.assertTrue(all(r["train_age"]==r["test_age"]=="" for r in site_rows))
        rows = list(csv.DictReader(out["overlap.csv"].splitlines()))
        for name in ALL:
            self.assertEqual(sum(int(r["pairs"]) for r in rows if r["method"]==name),766)

    def test_sealed_five_site_demo_and_rejected_paths(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            folder = base/"source"
            g,files = fixture("PRAD")
            files["study.json"] = files["study.json"].replace("Synthetic group","<script>label</script>")
            write_new(folder,files)
            seal(folder,"PRAD")
            args = SimpleNamespace(action="study",code="PRAD",inputs=folder,output=base/"results")
            with patch("genedock.cohort.graph",return_value=g):
                execute(args)
            text = (args.output/"index.html").read_text(encoding="utf-8")
            self.assertIn("&lt;script&gt;label",text)
            self.assertNotIn("<script>",text)
            self.assertIn("Fallback",text)
            with self.assertRaises(ValueError):
                execute(args)
            args.output = folder/"inside"
            with self.assertRaises(ValueError):
                execute(args)
            self.assertFalse(args.output.exists())

    def test_unknown_code_fails_before_fit(self):
        with self.assertRaises(ValueError):
            run("NONE")
