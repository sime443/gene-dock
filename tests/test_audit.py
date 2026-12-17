"""Aggregate reconciliation, fictional record matching and record-order checks."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
from scipy import sparse

from genedock.audit import OUT
from genedock.audit.__main__ import execute
from genedock.audit.intake import _audit_rows, _classification, profiles, stage
from genedock.audit.results import frozen, render, tables, validate, verify
from genedock.audit.run import _aligned, _hybrid, _largest, _scores, compute
from genedock.cohort import Cohort
from genedock.series.selection import Selection
from genedock.studies.synthetic import fixture
from test_series_selection import call, clinical


def person(n, **fields):
    return clinical(n, "OV", morphology="8441/3", **fields)


class RecordStates(unittest.TestCase):
    def test_repeated_specimens_one_person_and_eligibility_before_classification(self):
        known, samples = _classification([
            person(1), person(1, specimen="01B"), person(2, prior="Yes"),
            person(3, specimen="02A"), person(4, stage="Stage IV"), person(5, stage="Unknown")])
        self.assertEqual(sorted(known.values()), [0, 1])
        self.assertEqual(len(samples), 3)
        with self.assertRaises(ValueError):
            _classification([person(1), person(1, stage="Stage IV")])

    def test_distinguish_blank_other_and_absent_without_guessing_coverage(self):
        a, b, c, d = [person(i) for i in range(4)]
        records = [call(a, "", "") | {"Tumor_Sample_Barcode": ""},
                   call(person(1, specimen="02A")), call(d, "G2", portion="02"),
                   call(d), call(d, "G3", effect="synonymous_variant")]
        keys = {r["sample"] for r in (a, b, c, d)}
        missing = {r["submitter_id"] for r in (a, b, c)}
        tags, hits, states = _audit_rows(records, keys, missing)
        self.assertEqual(states, dict(absent_from_sample_and_barcode=1, blank_tag_gene_effect=1,
                                      other_specimen_type_only=1))
        saved = tags[d["submitter_id"]]
        self.assertEqual((hits[min(saved)], hits[max(saved)]), ({"G1"}, {"G2"}))
        self.assertEqual(_audit_rows(records[::-1], keys, missing), (tags, hits, states))
        for extra in (call(person(0, specimen="02A")), call(a) | {"Tumor_Sample_Barcode": ""},
                      call(d) | {"Tumor_Sample_Barcode": call(c)["Tumor_Sample_Barcode"]}):
            with self.assertRaises(ValueError):
                _audit_rows([*records, extra], keys, missing)

    def test_one_site_with_one_label_has_no_pairs(self):
        stats = stage([(0,1), (0,1), (1,1), (1,0), (1,0)])
        self.assertEqual(stats, dict(people=5, positive=3, negative=2, sites=2,
                                     sites_with_both_labels=1, opposite_label_pairs=2))

    def test_profile_sets_compare_mapped_symbols_only(self):
        g, _ = fixture("OV")
        old = Selection({"A": ("x", 1), "B": ("y", 0)},
                        {"A": {"DEMO0001"}, "B": {"DEMO0002"}}, {})
        alt = {"A": {"DEMO0001", "DEMO0003", "UNSEEN"}, "B": {"DEMO0002"}}
        a, b, stats = profiles(old, alt, np.array([True, False]), g)
        self.assertEqual(stats, dict(dual_aliquot=1, changed_mapped_gene_set=1,
                                     median_jaccard_in_dual=.5))
        self.assertEqual((a.loss.sum(), b.loss.sum()), (0, 1))
        with self.assertRaises(ValueError):
            profiles(old, alt, np.array([False, True]), g)
        with self.assertRaises(ValueError):
            profiles(old, dict(alt, A={"UNSEEN"}), np.array([True, False]), g)

    def test_held_out_changes_leave_training_rows_untouched(self):
        y = np.array([0, 1, 1, 0])
        s = np.array([2, 4, 4, 2])
        a = Cohort(sparse.eye(4, format="csr"), y, s, np.zeros(4))
        b = Cohort(sparse.eye(4, format="csr")[:, ::-1], y, s, np.ones(4))
        h = _hybrid(a, b, s==4)
        for choose, c in ((s==4,b), (s==2,a)):
            self.assertEqual((h.x[choose]!=c.x[choose]).nnz, 0)
            np.testing.assert_array_equal(h.loss[choose], c.loss[choose])

    def test_matching_counts_do_not_imply_same_people(self):
        mask = np.array([True, True, False])
        np.testing.assert_array_equal(_aligned([mask, mask.copy()]), mask)
        with self.assertRaises(ValueError):
            _aligned([mask, mask[::-1]])

    def test_unique_largest_required_and_gaps_in_site_codes_allowed(self):
        self.assertEqual(_largest([5, 5, 9]), 5)
        with self.assertRaises(ValueError):
            _largest([9, 5, 9, 5])

    def test_complete_refit_when_two_records_have_identical_hits(self):
        g, data = fixture("OV")
        people, hits = {}, {}
        for i, line in enumerate(data["participants.csv"].splitlines()[1:]):
            k, _, _, label = line.split(",")
            # A unique largest site and enough people in every two-site exclusion.
            site = 0 if i < 27 else 1+(i-27)//19
            people[k] = (site, int(label))
            hits[k] = set()
        for line in data["hits.csv"].splitlines()[1:]:
            k, gene = line.split(",")
            hits[k].add(gene)
        original = Selection(people, hits, {"allowed": len(people)})
        dual = np.arange(len(people)) < 5
        inputs = (original, hits, dual, {}, {})
        with patch("genedock.audit.run.read", return_value=inputs), \
             patch("genedock.audit.run.graph", return_value=g):
            d = compute(None)
        self.assertEqual(d["intake"]["dual_aliquot"], 5)
        self.assertEqual(d["intake"]["changed_mapped_gene_set"], 0)
        self.assertEqual(d["common"]["changed_mixed_status"], 0)
        self.assertEqual(d["common"]["sites"], 8)
        for row in d["runs"].values():
            self.assertEqual(row, d["runs"]["original"])
        for policy in d["choice_changes"].values():
            self.assertEqual(policy, dict(sites=0, largest=False))

    def test_half_points_and_dual_members_count_once_per_pair(self):
        x = np.array([0.,0.,1.,0.,0.])
        p = dict(adaptive=x, reference=-x, anchor=x*0)
        d = _scores(p, np.array([0,0,2]), np.array([1,4,3]), np.array([True, True, False]),
                    np.array([True,True,False,False,False]))
        self.assertEqual(d["all"]["pairs_with_dual"], 2)
        self.assertEqual(d["all"]["points"], dict(adaptive=2, reference=1, anchor=1.5))
        self.assertEqual(d["others"]["adaptive_minus_reference"], 1.0)


class AuditFiles(unittest.TestCase):
    def test_aggregate_reconciliation(self):
        d = frozen()
        files = tables(d)
        self.assertEqual({k: len(list(csv.DictReader(t.splitlines()))) for k,t in files.items()},
                         {"comparisons.csv":12, "flow.csv":5, "intake.csv":1, "choices.csv":2})
        contrasts = csv.DictReader(files["comparisons.csv"].splitlines())
        net = [float(r["net_points_vs_reference"]) for r in contrasts if r["group"] == "all"]
        self.assertEqual(net, [-73, -90, -94, -146])
        self.assertEqual(d["common"], dict(people=368,pairs=2308,sites=13,changed_mixed_status=0))

    def test_invalid_arithmetic_or_site_exposure_rejected(self):
        changes = (("study", "PRAD"), ("allowed", 578), ("intake.unmatched", 176),
                   ("intake.other_specimen_type_only", 2), ("intake.dual_aliquot", 50),
                   ("intake.median_jaccard_in_dual", float("nan")), ("stages.scored.sites", 14),
                   ("stages.classified.positive", 0), ("common.changed_mixed_status", 1),
                   ("choice_changes.reference.sites", 0), ("choice_changes.adaptive.largest", 0),
                   ("runs.original.all.points.adaptive", 1175.4), ("runs.held_out.all.people", 367),
                   ("runs.refitted.all.auroc.adaptive", .781), ("runs.held_out.all.pairs_with_dual", 815),
                   ("runs.reselected.largest.adaptive_minus_reference", .02))
        for path, value in changes:
            with self.subTest(path=path):
                data = frozen()
                obj = data
                *parts, field = path.split(".")
                for k in parts:
                    obj = obj[k]
                obj[field] = value
                with self.assertRaises(ValueError):
                    validate(data)

    def test_no_extra_identifier_fields_and_no_unpinned_tables(self):
        d = frozen()
        d["intake"]["private"] = "dummy"
        with self.assertRaises(ValueError):
            validate(d)
        d = frozen()
        d["intake"]["median_jaccard_in_dual"] = .2
        with self.assertRaisesRegex(ValueError, "differs"):
            render(d)

    def test_no_output_under_source_or_when_results_disagree(self):
        with TemporaryDirectory() as temp:
            folder = Path(temp).resolve()
            src = folder/"inputs"
            src.mkdir()
            with patch("genedock.audit.run.compute") as fit:
                with self.assertRaisesRegex(ValueError, "separate"):
                    execute(SimpleNamespace(action="run", tcga=src, output=src/"wrong"))
                fit.assert_not_called()
                with patch("genedock.audit.__main__.verify"):
                    fit.return_value = {}
                    with self.assertRaisesRegex(ValueError, "differs"):
                        execute(SimpleNamespace(action="run", tcga=src, output=folder/"out"))
            self.assertFalse((folder/"out").exists())
            self.assertFalse(list(src.iterdir()))

    def test_rebuild_and_verify(self):
        self.assertEqual(verify(), 6)
        with TemporaryDirectory() as temp:
            out = Path(temp).resolve()/"out"
            execute(SimpleNamespace(action="tables", output=out))
            self.assertEqual({p.name:p.read_bytes() for p in out.iterdir()},
                             {p.name:p.read_bytes() for p in OUT.iterdir()})
