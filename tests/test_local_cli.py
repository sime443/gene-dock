"""Exercise both local study commands with real fits on a fictional network."""

import contextlib
import csv
from dataclasses import replace
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from genedock import sha
from genedock.__main__ import main
from genedock.adaptive import ARMS, POLICIES
from genedock.studies.adaptive import COMPARISONS
from genedock.studies.synthetic import fixture
from genedock.studies.workspace import write_new


def command(*args):
    log = io.StringIO()
    with patch.object(sys, "argv", ["genedock", "studies", *map(str, args)]), \
            contextlib.redirect_stdout(log), contextlib.redirect_stderr(log), \
            patch("socket.socket", side_effect=AssertionError("Unexpected network access")):
        main()
    return log.getvalue()


def read(path):
    return json.loads(path.read_bytes())


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class StudyCommandTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def sealed(self, sizes, name="local"):
        graph, files = fixture("PRAD")
        graph = replace(graph, verified_content_sha256="c"*64, snapshot_sha256="d"*64)
        head, *roster = files["participants.csv"].splitlines()
        sites = [i for i, count in enumerate(sizes, 1) for _ in range(count)]
        rows = [head]
        for line, group in zip(roster, sites, strict=True):
            person, project, _, label = line.split(",")
            rows.append(f"{person},{project},S{group:03d},{label}")
        files["participants.csv"] = "\n".join(rows) + "\n"
        spec = json.loads(files["study.json"])
        spec.update(endpoint=f"<Private outcome {name}>", positive="Internal A", negative="Internal B")
        files["study.json"] = json.dumps(spec)
        folder = self.root / name
        write_new(folder, files)
        command("seal", "PRAD", folder)
        return graph, folder

    def run_study(self, graph, folder, name, method):
        out = self.root / name
        options = ["--adaptive"] if method == "adaptive" else []
        with patch("genedock.cohort.graph", return_value=graph) as loader:
            log = command("run", "PRAD", folder, out, *options)
        loader.assert_called_once_with()
        private, share = out / "private", out / "share"
        meta = read(folder / "study.json")
        record = read(private / "receipt.json")
        public = read(share / "summary.json")
        detail = (private / "index.html").read_text(encoding="utf-8")
        self.assertIn("&lt;Private outcome", detail)
        self.assertIn("Internal A", detail)
        self.assertIn("First AUROC", detail)
        self.assertNotIn("<Private outcome", detail)
        from genedock.studies.receipt import verify_run
        self.assertIn("Sealed study matched", verify_run(out, inputs=folder))
        self.assertEqual((record["project"], record["method"]), ("PRAD", method))
        self.assertEqual((public["project"], public["mode"]), ("PRAD", "research"))
        self.assertEqual(set(p.name for p in out.iterdir()), {"share", "private"})
        self.assertEqual({p.name for p in private.iterdir()},
                         {"receipt.json", "index.html", "metrics.json"} if options else {"receipt.json", "index.html"})
        self.assertEqual(record["share_sha256"], {p.name: sha(p) for p in share.iterdir()})
        code = (share / "run-code.txt").read_text().strip()
        page = (share / "index.html").read_text(encoding="utf-8")
        self.assertEqual(record["run_code"], code)
        self.assertIn(code, page)
        self.assertEqual(record["graph"]["snapshot_sha256"], graph.snapshot_sha256)
        self.assertEqual(record["counts"]["eligible"], 160)
        self.assertEqual(record["outcomes"]["eligible"], {"positive": 80, "negative": 80})
        combined = log + "".join(p.read_text(encoding="utf-8") for p in share.iterdir())
        for key, val in meta.items():
            if key not in ("project", "schema"):
                self.assertEqual(record[key], val)
                self.assertNotIn(val, combined)
        for marker in (graph.snapshot_sha256, graph.verified_content_sha256,
                       str(self.root), "paired_people", "supported_pairs", "definition_sha256"):
            self.assertNotIn(marker, combined)
        self.assertNotRegex(combined, r"\bP\d{6}\b|\bS\d{3}\b|DEMO\d{4}|<script")
        if options:
            stats = read(private / "metrics.json")
            self.assertEqual(record["private_sha256"]["metrics.json"], sha(private / "metrics.json"))
            self.assertEqual(record["counts"]["pairs"], stats["support"]["pairs"])
            self.assertEqual(record["counts"]["informative_sites"], stats["support"]["informative"])
            self.assertEqual(stats["status"], public["status"])
            self.assertEqual(set(public["models"]), set(ARMS + POLICIES))
            self.assertEqual(set(public["comparisons"]), set(COMPARISONS))
            for field in ("choices", "support", "effective", "differences"):
                self.assertNotIn(field, public)
            for model in ARMS:
                self.assertEqual(public["models"][model], round(stats["models"][model]["auc"], 3))
        return record, public, page, log

    def test_fixed_and_adaptive_share_only_rounded_reports(self):
        graph, folder = self.sealed([20]*8)
        fixed, baseline, _, _ = self.run_study(graph, folder, "first", "fixed")
        adaptive, selected, _, _ = self.run_study(graph, folder, "second", "adaptive")
        self.assertEqual(fixed["counts"], adaptive["counts"])
        self.assertEqual(adaptive["counts"]["pairs"], 766)
        self.assertEqual(adaptive["counts"]["informative_sites"], 8)
        self.assertNotEqual(fixed["run_code"], adaptive["run_code"])
        self.assertEqual(selected["status"], "supported")
        self.assertEqual(selected["models"]["adaptive"], round(460 / 766, 3))
        self.assertEqual(selected["models"]["reference"], round(461 / 766, 3))
        for key in ("anchor", "direct", "graph"):
            self.assertEqual(selected["models"][key], baseline["models"][key])
        _, changed = self.sealed([20]*8, name="alternate")
        other, repeated, _, _ = self.run_study(graph, changed, "third", "adaptive")
        self.assertEqual(repeated, selected)
        self.assertNotEqual(other["run_code"], adaptive["run_code"])
        self.assertNotEqual(other["definition_sha256"], adaptive["definition_sha256"])
        self.assertEqual(other["participants_sha256"], adaptive["participants_sha256"])

    def test_partial_fallback_is_explicit_and_preserves_mixed_policy_estimates(self):
        # Excluding the two 32-person sites leaves only 96 training profiles.
        graph, folder = self.sealed([32, 32, 24, 24, 24, 24])
        _, data, page, log = self.run_study(graph, folder, "partial", "adaptive")
        self.assertEqual(data["status"], "partial_fallback")
        self.assertIn("fallback", page.lower())
        self.assertIn("fallback", log.lower())
        self.assertIsNotNone(data["comparisons"]["primary"])
        for key in POLICIES:
            self.assertIsNotNone(data["models"][key])
        path = self.root / "partial"
        stats = read(path / "private" / "metrics.json")
        self.assertEqual(stats["support"]["supported_splits"], 4)
        self.assertEqual(stats["support"]["pairs"] - stats["support"]["supported_pairs"], 512)
        for name in ("models.csv", "comparisons.csv"):
            rows = table(path / "share" / name)
            self.assertEqual({r["selection_status"] for r in rows}, {"partial_fallback"})
            self.assertTrue(all(all(r.values()) for r in rows))

    def test_unsupported_policies_are_null_and_fixed_scores_remain_available(self):
        graph, folder = self.sealed([32]*5)
        _, data, page, log = self.run_study(graph, folder, "unsupported", "adaptive")
        self.assertEqual(data["status"], "fallback_only")
        self.assertIn("unavailable", page.lower())
        self.assertIn("fallback", log.lower())
        share = self.root / "unsupported" / "share"
        for record in table(share / "models.csv"):
            model = record["model"]
            self.assertEqual(record["selection_status"], "fallback_only")
            self.assertEqual(record["within_site_auroc"] == "", model in POLICIES)
            self.assertEqual(data["models"][model] is None, model in POLICIES)
        for record in table(share / "comparisons.csv"):
            key = record["comparison"]
            unavailable = bool(set(COMPARISONS[key]) & set(POLICIES))
            self.assertEqual(data["comparisons"][key] is None, unavailable)
            for field in ("delta", "equal_site_delta", "fixed_lo", "fixed_hi"):
                self.assertEqual(record[field] == "", unavailable)

    def test_demo_never_loads_the_real_graph_or_publishes_a_receipt(self):
        path = self.root / "demo"
        with patch("genedock.cohort.graph", side_effect=AssertionError):
            command("demo", "PRAD", path, "--adaptive")
        self.assertEqual({p.name for p in path.iterdir()},
                         {"summary.json", "index.html", "models.csv", "comparisons.csv"})
        obj = read(path / "summary.json")
        self.assertEqual((obj["mode"], obj["method"], obj["status"]),
                         ("synthetic", "adaptive", "supported"))
        self.assertIn("synthetic", (path / "index.html").read_text(encoding="utf-8").lower())

    def test_overlap_and_tampering_fail_before_graph_loading(self):
        _, folder = self.sealed([20]*8)
        with patch("genedock.cohort.graph", side_effect=AssertionError):
            for options in ([], ["--adaptive"]):
                self.assertRaises(SystemExit, command, "run", "PRAD", folder, folder / "run", *options)
            self.assertFalse((folder / "run").exists())
            (folder / "hits.csv").write_text("changed")
            out = self.root / "outside"
            self.assertRaises(SystemExit, command, "run", "PRAD", folder, out, "--adaptive")
            self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
