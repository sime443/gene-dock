"""Exercise the frozen selection rules using generated records only."""

import gzip
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from genedock.series import selection


def clinical(number, code="LUAD", *, specimen="01A", category="N0", prior="No",
             morphology="8140/3", kind="Primary Tumor", stage="Stage III", site="ZZ"):
    person = "-".join(("TCGA", site, f"{number:04d}"))
    return {
        "sample": person + "-" + specimen,
        "submitter_id": person,
        "project_id.project": "TCGA-" + code,
        "sample_type.samples": kind,
        "prior_treatment.diagnoses": prior,
        "morphology.diagnoses": morphology,
        "ajcc_pathologic_n.diagnoses": category,
        "figo_stage.diagnoses": stage,
    }


def call(row, gene="G1", effect="missense_variant", portion="01"):
    key = row["sample"]
    return dict(sample=key, Tumor_Sample_Barcode="-".join((key, portion + "D", "TEST", "00")),
                gene=gene, effect=effect)


def compressed(row):
    text = "\t".join(row) + "\r\n" + "\t".join(row.values()) + "\r\n"
    return gzip.compress(text.encode("utf-8-sig"), mtime=0)


class SeriesSelectionTests(unittest.TestCase):
    def test_n_categories_are_exact_and_independent_of_other_staging(self):
        for code in ("LUAD", "COAD", "READ", "PAAD"):
            for expected, categories in (
                (1, ("N1", "N1a", "N1b", "N1c", "N2", "N2a", "N2b", "N3")),
                (0, ("N0",)),
                (None, ("", "NX", "N0(i+)", "N4", "N2c", "N1 ", "n1", "Not Reported")),
            ):
                for category in categories:
                    with self.subTest(code=code, category=category):
                        row = clinical(1, code, category=category, morphology="8500/3")
                        result = selection.select(code, [row], [call(row)])
                        self.assertEqual(result.flow["allowed"], 1)
                        self.assertEqual(result.flow["known"], int(expected is not None))
                        self.assertEqual(list(result.people.values()),
                                         [] if expected is None else [("ZZ", expected)])

    def test_figo_staging(self):
        for expected, stages in (
            (1, "IV IVA IVB".split()),
            (0, "I IA IB IC II IIA IIB IIC III IIIA IIIB IIIC".split()),
            (None, ["", "IVC", "IIIc", "X", "Unknown"]),
        ):
            for stage in stages:
                row = clinical(1, "OV", stage=("Stage " + stage if stage else ""),
                               morphology="8441/3", category="N1")
                result = selection.select("OV", [row], [call(row)])
                with self.subTest(stage=stage):
                    self.assertEqual(result.flow["known"], int(expected is not None))
                    self.assertEqual(list(result.people.values()),
                                     [] if expected is None else [("ZZ", expected)])

    def test_gleason_uses_two_complete_patterns_and_threshold_eight(self):
        rows = []
        for first in range(2, 6):
            for second in range(2, 6):
                rows.append((f"Pattern {first}", f"Pattern {second}", int(first + second >= 8)))
        for invalid in ("", "Pattern 1", "Pattern 6", "Pattern 04", "4", "Pattern 4a"):
            rows.extend([(invalid, "Pattern 4", None), ("Pattern 4", invalid, None)])
        for first, second, expected in rows:
            with self.subTest(first=first, second=second):
                row = clinical(1, "PRAD")
                row["primary_gleason_grade.diagnoses"] = first
                row["secondary_gleason_grade.diagnoses"] = second
                result = selection.select("PRAD", [row], [call(row)])
                self.assertEqual(list(result.people.values()),
                                 [] if expected is None else [("ZZ", expected)])

    def test_histology_filters(self):
        for code, accepted in (("OV", ("8441/3", "8460/3", "8461/3")), ("PAAD", ("8500/3",))):
            for morphology in ("", "8440/3", "8441/3", "8460/3", "8461/3", "8500/3", "8140/3"):
                row = clinical(1, code, morphology=morphology)
                result = selection.select(code, [row], [call(row)])
                with self.subTest(code=code, morphology=morphology):
                    self.assertEqual(result.flow["primary"], 1)
                    self.assertEqual(result.flow["allowed"], int(morphology in accepted))
                    self.assertEqual(result.flow["eligible"], int(morphology in accepted))

    def test_flow_counts_unique_cases_at_each_gate(self):
        pos, neg, blank, unmatched = clinical(1, category="N1"), clinical(2), clinical(9), clinical(10)
        rows = [
            pos, clinical(1, specimen="01B", category="N2"), neg,
            clinical(3, category="NX"), clinical(4, prior="Yes"),
            clinical(5, prior=""), clinical(6, prior="Not Reported"),
            clinical(7, specimen="02A"), clinical(8, kind="Recurrent Tumor"),
            blank, unmatched, clinical(11, specimen="01"),
        ]
        # A blank aliquot and a different vial from the same person cannot establish coverage.
        calls = [call(row) for row in rows if row not in (blank, unmatched)]
        calls.extend([call(blank) | {"Tumor_Sample_Barcode": ""},
                      call(clinical(10, specimen="01B"))])
        result = selection.select("LUAD", rows, calls)
        self.assertEqual(result.flow, dict(primary=8, allowed=5, known=4, eligible=2, positive=1))
        self.assertEqual(result.people, {pos["submitter_id"]: ("ZZ", 1),
                                         neg["submitter_id"]: ("ZZ", 0)})

    def test_duplicate_case_checks_run_before_linking_to_mutations(self):
        a = clinical(1)
        for other in (a, clinical(1, specimen="01B", category="N1"),
                      clinical(2, code="READ"), clinical(2) | {"submitter_id": a["submitter_id"]}):
            with self.assertRaises(ValueError) as failure:
                selection.select("LUAD", [a, other], [])
            self.assertNotIn(a["submitter_id"], str(failure.exception))

    def test_aliquot_must_agree_with_full_sample(self):
        row = clinical(1)
        for invalid in (call(clinical(2)), call(clinical(1, specimen="01B")),
                        call(row, portion="X")):
            with self.assertRaises(ValueError):
                selection.select("LUAD", [row], [invalid | {"sample": row["sample"]}])

    def test_choose_first_aliquot_before_filtering_and_keep_empty_profiles(self):
        a, b, c, d = clinical(1), clinical(1, specimen="01B"), clinical(2), clinical(3, site="ZX")
        calls = [call(b), call(a, portion="02"), call(a, effect="synonymous_variant"),
                 call(c, gene=""), call(c, effect=""), call(d), call(d),
                 call(d, "G2", effect="intron_variant;stop_gained"), call(d, "G3", portion="02")]
        for order in (calls, reversed(calls)):
            result = selection.select("LUAD", [b, c, d, a], order)
            self.assertEqual(result.hits, {a["submitter_id"]: set(), c["submitter_id"]: set(),
                                           d["submitter_id"]: {"G1", "G2"}})
            network = SimpleNamespace(symbols={"G2": 0}, physical=SimpleNamespace(n=1))
            cohort = result.cohort(network)
            # The unique ZX case sorts before both ZZ cases.
            self.assertEqual(cohort.x.toarray().tolist(), [[1], [0], [0]])
            self.assertEqual(cohort.loss.tolist(), [1, 0, 0])
            self.assertEqual(cohort.site.tolist(), [0, 1, 1])

    def test_read_selection_uses_verified_project_and_bom_aware_gzip_reader(self):
        row = clinical(1, "COAD", category="N1c")
        data = {"TCGA-COAD.clinical.tsv.gz": compressed(row),
                "TCGA-COAD.somaticmutation_wxs.tsv.gz": compressed(call(row))}
        with patch.object(selection, "read_project", return_value=data) as read:
            result = selection.read_selection("fixture", "COAD")
            read.assert_called_once_with("fixture", "COAD")
        self.assertEqual(result.people, {row["submitter_id"]: ("ZZ", 1)})
        self.assertEqual(result.hits, {row["submitter_id"]: {"G1"}})

    def test_source_table_header_and_width(self):
        for text in ("", "a\ta\n1\t1\n", "a\tb\n1\n", "a\tb\n1\t2\t3\n"):
            with self.assertRaises(ValueError):
                list(selection.rows(gzip.compress(text.encode(), mtime=0)))
