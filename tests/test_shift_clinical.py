"""Synthetic checks for intake denominators, cohort linkage and case mix."""

import copy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from genedock.adaptive import external_inputs
from genedock.series.selection import select
from genedock.shift import clinical
from test_adaptive_inputs import call as target_call, clinical as target
from test_series_selection import call, clinical as sample


def annotated(row, age="61.25", gender="female"):
    return row | {clinical._AGE: age, clinical._GENDER: gender}


class Intake(unittest.TestCase):
    def source(self, code, records, calls):
        selected = select(code, records, calls)
        return clinical._profile(code, records, selected)

    def test_duplicate_specimens_count_once_and_age_is_person_weighted(self):
        a = annotated(sample(1), "45.5")
        b = annotated(sample(1, specimen="01B"), "45.5")
        c = annotated(sample(2), "65.5", "male")
        d = annotated(sample(3, site="ZX"), "90", "male")
        e = annotated(sample(4, site="ZX"), "", "")
        f = annotated(sample(5, site="ZY"), "55", "male")
        g = annotated(sample(6, category="NX", site="ZY"))
        h = annotated(sample(7, category="NX", site="XY"))
        records = [a, b, c, d, e, f, g, h]
        # A coding hit is not necessary for a matching call.
        calls = [call(row) for row in (a, b, c, d)] + [call(e, effect="synonymous_variant")]
        profiles = self.source("LUAD", records, calls)
        self.assertEqual(clinical.summarise(profiles.values()), {
            "allowed": 7, "known": 5, "eligible": 4, "age": 67.0,
            "age_missing": .25, "female": 1/3, "missing_outcome": 2/7, "missing_calls": 1/5})
        partial = clinical.summarise([profiles["ZY"]])
        self.assertEqual(partial["missing_outcome"], .5)
        self.assertEqual(partial["missing_calls"], 1)
        for field in ("age", "age_missing", "female"):
            self.assertIsNone(partial[field])
        empty = clinical.summarise([profiles["XY"]])
        self.assertIsNone(empty["missing_calls"])
        self.assertEqual(empty["missing_outcome"], 1)
        self.assertIsNone(clinical.summarise([])["missing_outcome"])

    def test_screening_precedes_outcome_and_demographics(self):
        a = annotated(sample(1, "PAAD", morphology="8500/3"), "", "")
        records = [a, annotated(sample(2, "PAAD", morphology="8500/3", prior="Yes")),
                   annotated(sample(3, "PAAD", morphology="8500/3", specimen="02A")),
                   annotated(sample(4, "PAAD", morphology="8140/3"))]
        result = clinical.summarise(self.source("PAAD", records, [call(r) for r in records]).values())
        self.assertEqual((result["allowed"], result["eligible"]), (1, 1))
        self.assertIsNone(result["age"])
        self.assertIsNone(result["female"])
        self.assertEqual(result["age_missing"], 1.0)

    def test_one_pattern_is_not_a_known_outcome(self):
        a = annotated(sample(1, "PRAD") | {"primary_gleason_grade.diagnoses": "Pattern 4",
                                          "secondary_gleason_grade.diagnoses": ""})
        result = clinical.summarise(self.source("PRAD", [a], [call(a)]).values())
        self.assertEqual([result[k] for k in ("allowed","known","eligible")], [1,0,0])

    def test_external_cases_match_source_criteria_without_inventing_sites(self):
        records = [annotated(target()), annotated(target("second", "one")),
                   annotated(target("third", "two", "NX")), annotated(target("fourth", "three")),
                   annotated(target("fifth", "four", pancreas=True)),
                   annotated(target("sixth", "five") | {"tumor_descriptor.samples": ""})]
        selected = external_inputs._select(records, [target_call(),target_call("fifth")])
        lung = clinical._profile("LUAD", records, selected["LUAD"], pooled=True)
        self.assertEqual(set(lung), {"external"})
        summary = clinical.summarise(lung.values())
        self.assertEqual([summary[k] for k in ("allowed", "known", "eligible")], [3,2,1])
        self.assertEqual(summary["missing_outcome"], 1/3)
        self.assertEqual(summary["missing_calls"], .5)
        pancreas = clinical._profile("PAAD", records, selected["PAAD"], pooled=True)
        self.assertEqual(clinical.summarise(pancreas.values())["eligible"], 1)

    def test_inconsistent_selection_or_age_is_rejected_without_identifiers(self):
        a = annotated(sample(1))
        selected = select("LUAD", [a], [call(a)])
        for failure in ("age", "gender", "site", "label", "count", "missing", "bad_age"):
            with self.subTest(failure=failure):
                records = [a.copy()]
                bad = copy.deepcopy(selected)
                if failure == "age":
                    records.append(annotated(sample(1, specimen="01B"), "44"))
                if failure == "gender":
                    records.append(annotated(sample(1, specimen="01B"), gender="male"))
                if failure == "site":
                    bad.people[a["submitter_id"]] = ("XX", 0)
                if failure == "label":
                    bad.people[a["submitter_id"]] = ("ZZ", 1)
                    bad.flow["positive"] = 1
                if failure == "count":
                    bad.flow["allowed"] += 1
                if failure == "missing":
                    records.clear()
                if failure == "bad_age":
                    records[0][clinical._AGE] = "NaN"
                with self.assertRaises(ValueError) as caught:
                    clinical._profile("LUAD", records, bad)
                self.assertNotIn(a["submitter_id"], str(caught.exception))

    def test_external_reader_verifies_the_bytes(self):
        name = external_inputs._CLINICAL + ".gz"
        with TemporaryDirectory() as tmp:
            folder = Path(tmp).resolve()
            (folder/name).write_bytes(b"test")
            catalog = {name: {"bytes":4}}
            with patch.object(external_inputs, "sources", return_value=catalog), \
                    patch.object(external_inputs, "_verify") as verify:
                self.assertEqual(clinical._external_clinical(folder), b"test")
                verify.assert_called_once_with({name:b"test"}, catalog)

    def test_external_reader_rejects_link_to_matching_bytes(self):
        name = external_inputs._CLINICAL + ".gz"
        with TemporaryDirectory() as tmp:
            folder = Path(tmp).resolve() / "inputs"
            folder.mkdir()
            target = folder.parent / "sample"
            target.write_bytes(b"test")
            try:
                (folder / name).symlink_to(target)
            except (NotImplementedError, PermissionError):
                self.skipTest("File symlink creation unavailable")
            except OSError as exc:
                if getattr(exc, "winerror", None) == 1314:
                    self.skipTest("Windows symlink privilege unavailable")
                raise
            with patch.object(external_inputs, "sources", return_value={name: {"bytes": 4}}), \
                    patch.object(external_inputs, "_verify") as verify:
                with self.assertRaises(ValueError):
                    clinical._external_clinical(folder)
                verify.assert_not_called()

    def test_sources_need_separate_roots(self):
        with TemporaryDirectory() as tmp, self.assertRaises(ValueError):
            clinical.read_profiles(Path(tmp), Path(tmp)/"external", {}, {})
