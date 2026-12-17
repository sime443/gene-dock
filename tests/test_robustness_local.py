"""Only fictional study data. Exercise both the study and demonstration commands."""
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from genedock.robustness import ALL
from genedock.robustness.__main__ import execute
from genedock.robustness.local import run
from genedock.studies.adaptive import demo
from genedock.studies.inputs import seal
from genedock.studies.synthetic import fixture
from genedock.studies.workspace import write_new


class LocalRobustness(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = run("COAD")

    def test_matched_demo_and_splits(self):
        rows = list(csv.DictReader(self.files["scores.csv"].splitlines()))
        self.assertEqual([x["model"] for x in rows],list(ALL))
        old = demo("COAD")
        trace = list(csv.DictReader(self.files["splits.csv"].splitlines()))
        self.assertEqual(len(trace), 8)
        for r in rows:
            model = r["model"]
            if model in old["models"]:
                self.assertEqual(float(r["points"]), old["models"][model]["points"])
            self.assertEqual(float(r["points"]), sum(float(t["points_"+model]) for t in trace))
        self.assertEqual(sum(int(t["test_pairs"]) for t in trace),old["support"]["pairs"])

    def test_private_reproducibility_and_labels(self):
        self.assertIn("Fictional example",self.files["index.html"])
        meta = json.loads(self.files["receipt.json"])
        self.assertEqual(meta["mode"],"synthetic")
        self.assertIsNone(meta["graph_sha256"])
        self.assertEqual(set(meta["outputs"]),set(self.files)-{"receipt.json"})
        for name,digest in meta["outputs"].items():
            self.assertEqual(digest, hashlib.sha256(self.files[name].encode()).hexdigest())
            self.assertNotIn("P000001",self.files[name])
        self.assertNotIn("<script",self.files["index.html"].lower())

    def test_five_site_sealed_fixture_cannot_select_after_two_exclusions(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            folder = base/"source"
            graph, files = fixture("COAD")
            files["study.json"] = files["study.json"].replace("Synthetic group","<script>Research</script>")
            write_new(folder,files)
            seal(folder,"COAD")
            out = base/"study"
            args = SimpleNamespace(action="study", inputs=folder, code="COAD", output=out)
            with patch("genedock.cohort.graph",return_value=graph):
                execute(args)
            page = (out/"index.html").read_text()
            self.assertIn("No supported pairs",page)
            self.assertNotIn("<script>",page)
            self.assertIn("&lt;script&gt;Research",page)
            self.assertEqual(json.loads((out/"receipt.json").read_bytes())["mode"],"research")
            with self.assertRaises(ValueError):
                execute(args)
            with self.assertRaises(ValueError):
                execute(SimpleNamespace(action="study", inputs=folder, code="COAD", output=folder/"run"))
            self.assertFalse((folder/"run").exists())

    def test_unknown_code_before_outputs(self):
        with self.assertRaises(ValueError):
            run("WRONG")
