"""Local verification has no network or numerical runtime requirement."""

from dataclasses import replace
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from genedock import ROOT, sha
from genedock.studies import inputs, maf, receipt, reports
from genedock.studies.analysis import prepare, evaluate
from genedock.studies.synthetic import fixture
from genedock.studies.workspace import write_new


class RunVerification(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.graph = self.root / "test.bin"
        self.graph.write_bytes(b"Fictional graph bytes for a digest check only")
        network, self.tables = fixture("OV")
        self.network = replace(network, snapshot_sha256=sha(self.graph),
                               verified_content_sha256="d" * 64)
        self.folder = self.root / "source"
        self.out = self.root / "result"

    def publish(self, imported=False):
        if imported:
            roster = self.root / "roster.csv"
            calls = self.root / "input.maf"
            ids = {}
            rows = ["sample_id,project,site,label"]
            for line in self.tables["participants.csv"].splitlines()[1:]:
                person, project, site, y = line.split(",")
                ids[person] = "-".join(("TCGA", site[-2:], person[-4:], "01"))
                rows.append(f"{ids[person]},{project},{site[-2:]},{y}")
            roster.write_text("\n".join(rows) + "\n", encoding="utf-8")
            events = ["Tumor_Sample_Barcode\tHugo_Symbol\tVariant_Classification"]
            for line in self.tables["hits.csv"].splitlines()[1:]:
                person, symbol = line.split(",")
                events.append(f"{ids[person]}\t{symbol}\tMissense_Mutation")
            calls.write_text("\n".join(events) + "\n", encoding="utf-8")
            maf.convert("OV", roster, calls, self.folder, include_definition=True)
            definition = self.folder / "study.json"
            meta = json.loads(definition.read_bytes())
            meta.update(endpoint="Synthetic only", positive="Yes", negative="No")
            definition.write_text(json.dumps(meta), encoding="utf-8")
        else:
            write_new(self.folder, self.tables)
        inputs.seal(self.folder, "OV")
        people, hits, meta = inputs.read_study(self.folder, "OV")
        study = prepare(people, hits, self.network)
        files = reports.render(evaluate(study, "OV", mode="research"))
        receipt.publish(self.out, files, meta, study, "fixed")

    def test_check_without_dependencies_and_match_optional_inputs(self):
        self.publish(True)
        info = json.loads((self.out/"private"/"receipt.json").read_bytes())
        self.assertEqual(info["schema"],2)
        self.assertEqual(info["import_counts"]["retained"],160)
        self.assertIn("Import counts", (self.out/"private"/"index.html").read_text(encoding="utf-8"))
        self.assertNotIn("import_counts", (self.out/"share"/"summary.json").read_text(encoding="utf-8"))
        command = [sys.executable, "-BS", "-m", "genedock", "verify-run", str(self.out),
                   "--inputs", str(self.folder), "--graph", str(self.graph)]
        result = subprocess.run(command, capture_output=True, text=True, cwd=ROOT, check=True)
        self.assertIn("Sealed study matched", result.stdout)
        self.assertIn("Graph file matched", result.stdout)
        self.assertNotIn(str(self.root), result.stdout + result.stderr)
        self.assertIn("unchecked", receipt.verify_run(self.out))
        self.graph.write_bytes(b"Different graph")
        self.assertRaises(ValueError, receipt.verify_run, self.out, graph=self.graph)
        (self.folder/"import.json").unlink()
        self.assertRaises(ValueError, receipt.verify_run, self.out, inputs=self.folder)

    def test_receipt_change_and_replaced_csv_rejected_without_echoing_source(self):
        self.publish()
        log = self.out/"private"/"receipt.json"
        raw = log.read_bytes()
        meta = json.loads(raw)
        meta["graph"]["snapshot_sha256"] = "b"*64
        for data in (json.dumps(meta), '{"method":"x","method":"y"}', 'null', '{"x":1e500}'):
            log.write_text(data)
            self.assertRaises(ValueError, receipt.verify_run, self.out)
        log.write_bytes(raw)
        report = self.out/"share"/"models.csv"
        expected = report.read_bytes()
        report.write_bytes(b"Private example marker")
        with self.assertRaises(ValueError) as caught:
            receipt.verify_run(self.out)
        self.assertNotIn("marker", str(caught.exception))
        self.assertNotIn(str(self.root), str(caught.exception))
        report.unlink()
        self.assertRaises(ValueError, receipt.verify_run, self.out)
        report.write_bytes(expected)
        self.assertIn("Verified fixed", receipt.verify_run(self.out))
        (self.out/"share"/"extra.csv").touch()
        self.assertRaises(ValueError, receipt.verify_run, self.out)

    def test_symbolic_links_are_rejected_even_if_content_matches(self):
        self.publish()
        page = self.out/"private"/"index.html"
        target = page.rename(self.root/"same.html")
        try:
            page.symlink_to(target)
        except (OSError, NotImplementedError):
            self.skipTest("Symlinks unavailable")
        self.assertRaises(ValueError, receipt.verify_run, self.out)

    def test_previous_split_layout_is_labelled_legacy(self):
        self.publish()
        private = self.out/"private"
        (private/"index.html").unlink()
        path = private/"receipt.json"
        info = json.loads(path.read_bytes())
        for key in ("mode","sealed_study","receipt_sha256","outputs","selection"):
            del info[key]
        info.update(schema=1,version="3.6",private_sha256={})
        path.write_text(json.dumps(info), encoding="utf-8")
        self.assertIn("Legacy format", receipt.verify_run(self.out,inputs=self.folder))

    def test_both_diagnostic_workflows_and_replaced_file(self):
        from genedock.robustness import local as robustness
        from genedock.shift import local as shift
        write_new(self.folder, self.tables)
        inputs.seal(self.folder, "OV")
        for method, runner in (("shift", shift),("robustness",robustness)):
            with self.subTest(method=method):
                with patch("genedock.cohort.graph",return_value=self.network):
                    files = runner.run("OV", self.folder)
                folder = self.root / method
                write_new(folder, files)
                result = receipt.verify_run(folder,inputs=self.folder,graph=self.graph)
                self.assertIn("Verified "+method, result)
                self.assertIn("Sealed study matched", result)
                info = json.loads(files["receipt.json"])
                self.assertEqual(info["schema"],2)
                self.assertEqual(info["selection"], {"status":"fallback_only","supported_pairs":0})
                self.assertEqual(info["graph"]["verified_content_sha256"],"d"*64)
                (folder/"site-flow.csv").write_text("replaced")
                self.assertRaises(ValueError, receipt.verify_run, folder)

    def test_demo_without_real_provenance(self):
        from genedock.shift import local
        files = local.run("OV")
        write_new(self.out, files)
        self.assertIn("Fictional demo", receipt.verify_run(self.out))
        self.assertRaises(ValueError,receipt.verify_run,self.out,graph=self.graph)


if __name__ == "__main__":
    unittest.main()
