"""Offline checks of the CPTAC-3 assembly and acquisition using invented records."""

import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from genedock.adaptive import external_inputs as inputs
from genedock.series import sources
from genedock.series.selection import Selection


def clinical(sample="first", person="one", category="N0", pancreas=False):
    return {
        "sample": sample,
        "submitter_id": person,
        "project_id.project": "CPTAC-3",
        "sample_type.samples": "Primary Tumor",
        "tumor_descriptor.samples": "Primary",
        "diagnosis_pathologically_confirmed.samples": "Yes",
        "diagnosis_is_primary_disease.diagnoses": "True",
        "primary_site": "Pancreas" if pancreas else "Bronchus and lung",
        "morphology.diagnoses": "8500/3" if pancreas else "8140/3",
        "ajcc_pathologic_n.diagnoses": category,
    }


def call(sample="first", tag="sample-tag", gene="G1", effect="missense_variant"):
    return dict(sample=sample, Tumor_Sample_Barcode=tag, gene=gene, effect=effect)


class ExternalSelectionTests(unittest.TestCase):
    def test_eligibility_fields_and_case_counts(self):
        records = [clinical(), clinical("second", "two", "N2b", True)]
        result = inputs._select(records, [call(), call("second")])
        self.assertEqual(set(result), {"LUAD", "PAAD"})
        self.assertIsInstance(result["LUAD"], Selection)
        self.assertEqual(result["LUAD"].people, {"one": ("external", 0)})
        self.assertEqual(result["PAAD"].people, {"two": ("external", 1)})
        self.assertEqual(result["LUAD"].flow, dict(eligible=1, positive=0))
        self.assertEqual(result["PAAD"].flow, dict(eligible=1, positive=1))
        for row in records:
            for field in ("primary_site", "morphology.diagnoses", "sample_type.samples",
                          "tumor_descriptor.samples", "diagnosis_pathologically_confirmed.samples",
                          "diagnosis_is_primary_disease.diagnoses"):
                with self.subTest(field=field):
                    result = inputs._select([row | {field: ""}], [call(row["sample"])])
                    self.assertFalse(any(item.people for item in result.values()))

    def test_exact_categories(self):
        for category in ("N1", "N1a", "N1b", "N1c", "N2", "N2a", "N2b", "N3"):
            result = inputs._select([clinical(category=category)], [call()])["LUAD"]
            self.assertEqual(result.flow, dict(eligible=1, positive=1))
        for category in ("NX", "N2c", "N1 ", "N0(i+)", "", "Unknown"):
            result = inputs._select([clinical(category=category)], [call()])["LUAD"]
            self.assertFalse(result.people)

    def test_clinical_failures_precede_matching_and_do_not_echo_records(self):
        for records in ([clinical(), clinical("other", category="N2")],
                        [clinical(), clinical("other", pancreas=True)],
                        [clinical(), clinical(person="two")],
                        [clinical(person=" ")],
                        [clinical() | {"project_id.project": "other"}]):
            with self.assertRaises(ValueError) as failure:
                inputs._select(records, [])
            self.assertNotIn("first", str(failure.exception))
            self.assertNotIn("one", str(failure.exception))

    def test_matching_requires_a_complete_call(self):
        incomplete = [call("first-part"), call(tag=" "), call(gene=""), call(effect="\t")]
        result = inputs._select([clinical()], incomplete)["LUAD"]
        self.assertEqual(result.flow, dict(eligible=0, positive=0))

    def test_pair_selection_precedes_coding_and_is_order_invariant(self):
        records = [clinical("a", category="N1"), clinical("b", category="N2"),
                   clinical("c", "two"), clinical("d", "two")]
        calls = [call("a", "z"), call("b", "a", "G2"), call("a", "a", "G3", "intron_variant"),
                 call("d", "a", "G4", "intron_variant;stop_gained"), call("d", "a", "G4"),
                 call("d", "a", "G5"), call("c", "0", " "), call("c", "z", "G6")]
        for seq in (calls, reversed(calls)):
            result = inputs._select(records, seq)["LUAD"]
            self.assertEqual(result.flow, dict(eligible=2, positive=1))
            self.assertEqual(result.hits, {"one": set(), "two": {"G4", "G5"}})


def compressed(record):
    text = "\t".join(record) + "\n" + "\t".join(record.values()) + "\n"
    return gzip.compress(text.encode(), mtime=0)


def fixture():
    meta = dict(cohort="GDC CPTAC-3", version="04-09-2024")
    return {
        "CPTAC-3.clinical.tsv.gz": compressed(clinical()),
        "CPTAC-3.clinical.tsv.json": json.dumps(dict(meta, type="clinicalMatrix")).encode(),
        "CPTAC-3.somaticmutation_wxs.tsv.gz": compressed(call()),
        "CPTAC-3.somaticmutation_wxs.tsv.json": json.dumps(
            dict(meta, type="mutationVector", assembly="hg38")).encode(),
    }


def catalog(data):
    return {name: dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(),
                       url="https://gdc.xenahubs.net/download/" + name)
            for name, raw in data.items()}


class ExternalSourceTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.folder = self.root / "four"
        self.data = fixture()

    def test_catalog_pinned(self):
        records = inputs.sources()
        self.assertEqual(records.keys(), self.data.keys())
        for name, record in records.items():
            self.assertEqual(record["url"], "https://gdc.xenahubs.net/download/" + name)
            self.assertGreater(record["bytes"], 0)
            self.assertRegex(record["sha256"], r"^[a-f0-9]{64}$")
        with patch.object(Path, "read_bytes", return_value=b"{}"), self.assertRaises(ValueError):
            inputs.sources()

    def download(self, record):
        return self.data[record["url"].split("/")[-1]]

    def test_fetch_and_read_offline_with_no_overwrite(self):
        with patch.object(inputs, "sources", return_value=catalog(self.data)), \
                patch.object(sources, "_download", side_effect=self.download) as download:
            inputs.fetch(self.folder)
            result = inputs.read_external(self.folder)
            self.assertEqual(result["LUAD"].hits, {"one": {"G1"}})
            self.assertEqual(result["PAAD"].flow, dict(eligible=0, positive=0))
            with self.assertRaises(ValueError):
                inputs.fetch(self.folder)
            with patch.object(sources, "ROOT", self.root), self.assertRaises(ValueError):
                inputs.fetch(self.root / "inside")
            self.assertEqual(download.call_count, 4)

    def test_wrong_metadata_or_bytes_rejected_before_saving(self):
        for name, original, replacement in (
            ("CPTAC-3.clinical.tsv.json", b"CPTAC-3", b"another"),
            ("CPTAC-3.somaticmutation_wxs.tsv.json", b"hg38", b"hg19"),
            ("CPTAC-3.somaticmutation_wxs.tsv.json", b"04-09-2024", b"04-09-2000"),
        ):
            self.data = fixture()
            self.data[name] = self.data[name].replace(original, replacement)
            with patch.object(inputs, "sources", return_value=catalog(self.data)), \
                    patch.object(sources, "_download", side_effect=self.download), \
                    self.assertRaises(ValueError):
                inputs.fetch(self.folder)
            self.assertFalse(self.folder.exists())
        self.data = fixture()
        self.data["CPTAC-3.clinical.tsv.gz"] = compressed(clinical(category="N2"))
        with patch.object(inputs, "sources", return_value=catalog(fixture())), \
                patch.object(sources, "_download", side_effect=self.download), \
                self.assertRaises(ValueError):
            inputs.fetch(self.folder)
        self.assertFalse(self.folder.exists())

    def test_reject_missing_extra_changed_and_linked_files(self):
        self.folder.mkdir()
        with patch.object(inputs, "sources", return_value=catalog(self.data)):
            for name, raw in self.data.items():
                with self.assertRaises(ValueError):
                    inputs.read_external(self.folder)
                (self.folder / name).write_bytes(raw)
            extra = self.folder / "extra"
            extra.touch()
            with self.assertRaises(ValueError):
                inputs.read_external(self.folder)
            extra.unlink()
            for name, raw in self.data.items():
                path = self.folder / name
                path.write_bytes(b"x" * len(raw))
                with self.assertRaises(ValueError):
                    inputs.read_external(self.folder)
                path.write_bytes(raw)
            with patch.object(sources, "ROOT", self.root), self.assertRaises(ValueError):
                inputs.read_external(self.folder)
            other = path.rename(self.root / "outside")
            for link in (path.hardlink_to, path.symlink_to):
                try:
                    link(other)
                except (OSError, NotImplementedError):
                    self.skipTest("Links unavailable")
                with self.assertRaises(ValueError):
                    inputs.read_external(self.folder)
                path.unlink()
