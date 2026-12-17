"""Synthetic study folders exercise the local import and mapping boundaries."""

import hashlib
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

from genedock.studies import inputs


ROSTER = (b"person_id,project,site,label\nP000003,LUAD,S001,0\nP000001,LUAD,S003,1\n"
          b"P000004,LUAD,S002,0\nP000002,LUAD,S001,1\n")
HITS = (b"person_id,gene\nP000001,G2\nP000001,G1\nP000003,G4\nP000003,G3\n"
        b"P000004,G1\nP000004,G3\n")
DEFINITION = (b'{"endpoint":"Synthetic outcome","negative":"No","positive":"Yes",'
              b'"project":"LUAD","schema":1}')
TEMPLATE = dict(json.loads(DEFINITION), participants_sha256="", hits_sha256="", definition_sha256="")


class StudyInputTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.folder = self.root / "study"
        self.folder.mkdir()
        self.manifest = self.folder / "study.json"
        self.manifest.write_text(json.dumps(TEMPLATE), encoding="utf-8")
        self.roster = self.folder / "participants.csv"
        self.hits = self.folder / "hits.csv"
        self.roster.write_bytes(ROSTER)
        self.hits.write_bytes(HITS)

    def reject(self, operation=inputs.seal, code="LUAD"):
        before = self.manifest.read_bytes()
        with self.assertRaises(ValueError) as failure:
            operation(self.folder, code)
        for token in ("P000", "S003", "PRIVATE", str(self.root)):
            self.assertNotIn(token, str(failure.exception))
        self.assertEqual(self.manifest.read_bytes(), before)

    def test_seal_once_and_check_exact_bytes(self):
        self.reject(inputs.read_inputs)
        inputs.seal(self.folder, "LUAD")
        expected = dict(TEMPLATE, participants_sha256=hashlib.sha256(ROSTER).hexdigest(),
                        definition_sha256=hashlib.sha256(DEFINITION).hexdigest(),
                        hits_sha256=hashlib.sha256(HITS).hexdigest())
        self.assertEqual(json.loads(self.manifest.read_bytes()), expected)
        self.reject()
        self.reject(inputs.read_inputs, "LUSC")
        for path, data in ((self.roster, ROSTER), (self.hits, HITS)):
            path.write_bytes(data.replace(b"\n", b"\r\n"))
            self.reject(inputs.read_inputs)
            path.write_bytes(data)

    def test_definition_pins_meaning_independently_of_json_layout(self):
        inputs.seal(self.folder, "LUAD")
        meta = json.loads(self.manifest.read_bytes())
        self.manifest.write_text(json.dumps(meta, sort_keys=True), encoding="utf-8")
        inputs.read_inputs(self.folder, "LUAD")
        for change in ({"endpoint": "Edited"}, {"positive": "Present"}, {"negative": "Absent"},
                       {"positive": "No", "negative": "Yes"}, {"definition_sha256": ""}):
            self.manifest.write_text(json.dumps(meta | change), encoding="utf-8")
            self.reject(inputs.read_inputs)

    def test_failed_seal_preserves_template_and_allows_retry(self):
        with patch.object(Path, "replace", side_effect=PermissionError("PRIVATE")):
            self.reject()
        inputs.seal(self.folder, "LUAD")
        inputs.read_inputs(self.folder, "LUAD")

    def test_mapping_retains_empty_and_unmapped_rows_in_id_order(self):
        inputs.seal(self.folder, "LUAD")
        people, hits = inputs.read_inputs(self.folder, "LUAD")
        self.assertEqual(people["P000001"], ("S003", 1))
        self.assertEqual(hits["P000001"], {"G1", "G2"})
        self.assertEqual(hits["P000002"], set())
        graph = SimpleNamespace(symbols={"G1": 2, "G2": 0}, physical=SimpleNamespace(n=3))
        cohort = inputs.assemble(people, hits, graph)
        self.assertEqual(cohort.x.format, "csr")
        self.assertEqual(cohort.x.toarray().tolist(), [[1, 0, 1], [0, 0, 0], [0, 0, 0], [0, 0, 1]])
        self.assertEqual(cohort.y.tolist(), [1, 1, 0, 0])
        self.assertEqual(cohort.site.tolist(), [2, 0, 0, 1])
        self.assertEqual(cohort.loss.tolist(), [0, 0, 2, 1])
        graph.symbols["G2"] = 2
        merged = inputs.assemble(people, hits, graph)
        self.assertEqual(merged.x[0].toarray().tolist(), [[0, 0, 1]])
        self.assertEqual(merged.loss[0], 0)

    def test_header_only_hits_preserves_entire_roster(self):
        self.hits.write_bytes(b"person_id,gene\n")
        inputs.seal(self.folder, "LUAD")
        people, hits = inputs.read_inputs(self.folder, "LUAD")
        graph = SimpleNamespace(symbols={"G1": 0}, physical=SimpleNamespace(n=1))
        cohort = inputs.assemble(people, hits, graph)
        self.assertEqual(cohort.x.shape, (4, 1))
        self.assertEqual(cohort.x.nnz, 0)
        self.assertEqual(cohort.loss.tolist(), [0] * 4)

    def test_matching_digest_does_not_excuse_invalid_data(self):
        malformed = HITS + b"P000001,PRIVATE VALUE\n"
        self.hits.write_bytes(malformed)
        metadata = dict(TEMPLATE, participants_sha256=hashlib.sha256(ROSTER).hexdigest(),
                        definition_sha256=hashlib.sha256(DEFINITION).hexdigest(),
                        hits_sha256=hashlib.sha256(malformed).hexdigest())
        self.manifest.write_text(json.dumps(metadata), encoding="utf-8")
        self.reject(inputs.read_inputs)

    def test_manifest_contract(self):
        for change in ({"schema": True}, {"schema": 1.0}, {"project": "TCGA-LUAD"},
                       {"positive": "No"}, {"endpoint": ""}, {"endpoint": "x" * 256},
                       {"negative": "PRIVATE\nlabel"}, {"extra": 1}, {"positive": 1},
                       {"hits_sha256": "0" * 64}, {"participants_sha256": None},
                       {"definition_sha256": "0" * 64}):
            with self.subTest(fields=list(change)):
                self.manifest.write_text(json.dumps(TEMPLATE | change), encoding="utf-8")
                self.reject()
        for data in ('{"schema":1,' + json.dumps(TEMPLATE)[1:], '{"PRIVATE":', '{}'):
            self.manifest.write_text(data, encoding="utf-8")
            self.reject()

    def test_invalid_roster_or_outcome(self):
        for data in (ROSTER.replace(b"project,site", b"site,project"),
                     ROSTER + b"P000001,LUAD,S001,1\n", ROSTER.replace(b"P000002", b"PRIVATE"),
                     ROSTER.replace(b"LUAD", b"LUSC", 1), ROSTER.replace(b"S003", b"S03"),
                     ROSTER.replace(b",1\n", b",01\n", 1), ROSTER.replace(b",1\n", b",0\n"),
                     ROSTER.replace(b"S003", b"S002"), ROSTER + b"\xff\n"):
            self.roster.write_bytes(data)
            self.reject()

    def test_project_syntax_even_when_sources_agree(self):
        for code in ("TCGA-LUAD", "luad", "L", "LUAD1", "ABCDE", "OV"):
            self.roster.write_bytes(ROSTER.replace(b"LUAD", code.encode("ascii")))
            self.manifest.write_text(json.dumps(TEMPLATE | {"project": code}), encoding="utf-8")
            if code == "OV":
                inputs.seal(self.folder, code)
                self.assertEqual(len(inputs.read_inputs(self.folder, code)[0]), 4)
            else:
                self.reject(code=code)

    def test_invalid_hit_or_duplicate_pair(self):
        for row in (b"P000001,G1", b"P000005,G1", b"P000001,", b"P000002,G1,PRIVATE",
                    b"P000002,PRIVATE VALUE", b'P000002,"PRIVATE', b"P000001,NA",
                    b"P000001,Unknown", b"P000001,0", b"P000002,TCGA-PRIVATE",
                    b"P000002," + b"G" * 65, b""):
            self.hits.write_bytes(HITS + row + b"\n")
            self.reject()
        self.hits.write_bytes(HITS.replace(b"person_id,gene", b"person_id,symbol"))
        self.reject()

    def test_external_folder_and_exact_file_set(self):
        with patch.object(inputs, "ROOT", self.root):
            self.reject()
        extra = self.folder / "PRIVATE"
        extra.touch()
        self.reject()
        extra.unlink()
        self.hits.unlink()
        self.reject()

    def test_linked_files(self):
        inputs.seal(self.folder, "LUAD")
        outside = self.hits.rename(self.root / "PRIVATE")
        try:
            self.hits.hardlink_to(outside)
            self.reject(inputs.read_inputs)
            self.hits.unlink()
            self.hits.symlink_to(outside)
        except (OSError, NotImplementedError):
            self.skipTest("Link creation unavailable")
        self.reject(inputs.read_inputs)

    def test_actionable_input_diagnostics_without_values(self):
        for path, bad, message in (
            (self.roster, b"\xef\xbb\xbf"+ROSTER, "participants.csv header.*BOM"),
            (self.roster, ROSTER.replace(b"P000001", b"PRIVATE"), "participants.csv line 3"),
            (self.hits, HITS+b"P000001,G2\n", "hits.csv line 8.*Duplicate"),
            (self.hits, HITS+b"P000999,PRIVATE\n", "hits.csv line 8.*absent"),
            (self.hits, HITS+b'P000001,"PRIVATE', "hits.csv near line 8"),
            (self.hits, HITS+b"P000001,\xffPRIVATE\n", "hits.csv encoding.*UTF-8"),
            (self.manifest, b'{"PRIVATE":', "study.json.*malformed"),
        ):
            original = path.read_bytes()
            path.write_bytes(bad)
            with self.assertRaisesRegex(ValueError, message) as exc:
                inputs.seal(self.folder, "LUAD")
            for secret in ("PRIVATE", "P000", "S003", str(self.root)):
                self.assertNotIn(secret, str(exc.exception))
            path.write_bytes(original)
        inputs.seal(self.folder, "LUAD")
