"""Synthetic regression checks for project isolation, feasibility and aggregate reporting."""

import contextlib
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from threadpoolctl import threadpool_limits

from genedock import ARMS, CONTRASTS
from genedock.__main__ import inventory, main
from genedock.benchmark import score
from genedock.studies.analysis import _predict, prepare
from genedock.studies.catalog import CODES, profile, validate_catalog
from genedock.studies.inputs import read_inputs, seal
from genedock.studies.synthetic import demo, fixture
from genedock.studies.workspace import write_new


def command(*argv):
    log = io.StringIO()
    with patch.object(sys, "argv", ["genedock", "studies", *map(str, argv)]):
        with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
            main()
    return log.getvalue()


class IndependentStudies(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.folder = self.root / "cohort"

    def inputs(self, code="LUAD"):
        network, files = fixture(code)
        write_new(self.folder, files)
        seal(self.folder, code)
        people, hits = read_inputs(self.folder, code)
        return network, people, hits

    def test_catalog_and_initialization(self):
        validate_catalog()
        self.assertEqual(len(CODES), 33)
        self.assertEqual(len(command("list").splitlines()), 33)
        for code in CODES:
            out = self.root / code
            command("init", code, out)
            self.assertIn(profile(code)["name"], command("show", code.lower()))
            self.assertEqual({p.name for p in out.iterdir()},
                             {"participants.csv", "hits.csv", "study.json"})
            spec = json.loads((out / "study.json").read_bytes())
            self.assertEqual(spec["project"], code)
            for field in ("endpoint", "positive", "negative", "definition_sha256"):
                self.assertEqual(spec[field], "")
            self.assertRaises(ValueError, seal, out, code)
        self.assertRaises(ValueError, profile, "../docs")
        self.assertRaises(ValueError, profile, "MISC")

    def test_demo_same_fixture_across_projects(self):
        with patch("genedock.cohort.graph", side_effect=AssertionError):
            first, second = demo("COAD"), demo("LAML")
        self.assertEqual(first["mode"], "synthetic")
        self.assertNotEqual(first.pop("project"), second.pop("project"))
        self.assertEqual(first, second)

    def test_command_demo_export(self):
        command("demo", "PRAD", self.folder)
        report = json.loads((self.folder / "summary.json").read_bytes())
        self.assertEqual((report["project"], report["mode"]), ("PRAD", "synthetic"))
        self.assertEqual(set(report["models"]), set(ARMS))
        self.assertEqual(set(report["comparisons"]), set(CONTRASTS))
        self.assertRaises(SystemExit, command, "demo", "PRAD", self.folder)

    def test_local_route_checks_and_no_private_fields(self):
        g, people, hits = self.inputs("OV")
        output = self.root / "out"
        with patch("genedock.cohort.graph", return_value=g) as external:
            command("check", "OV", self.folder)
            external.assert_not_called()
            command("check", "OV", self.folder, "--with-graph")
            command("run", "OV", self.folder, output)
            self.assertEqual(external.call_count, 2)
        self.assertEqual({p.name for p in output.iterdir()}, {"private", "share"})
        self.assertTrue((output / "private" / "receipt.json").is_file())
        output = output / "share"
        self.assertEqual({p.name for p in output.iterdir()},
                         {"summary.json", "models.csv", "comparisons.csv", "index.html", "run-code.txt"})
        summary = json.loads((output / "summary.json").read_bytes())
        self.assertEqual(summary["mode"], "research")
        self.assertEqual(summary["models"], demo("OV")["models"])
        text = "".join(p.read_text(encoding="utf-8") for p in output.iterdir())
        meta = json.loads((self.folder / "study.json").read_bytes())
        for value in (str(self.root), meta["endpoint"], *people, *g.symbols,
                      *(v for k, v in meta.items() if k.endswith("_sha256"))):
            self.assertNotIn(value, text)

    def test_mismatch_never_creates_report(self):
        self.inputs()
        out = self.root / "out"
        self.assertRaises(SystemExit, command, "run", "LUSC", self.folder, out)
        self.assertFalse(out.exists())

    def test_absent_gene_mapping(self):
        g, people, hits = self.inputs()
        with self.assertRaisesRegex(ValueError, "mapped"):
            prepare(people, {key: set() for key in hits}, g)

    def test_observed_rare_features_required(self):
        g, people, hits = self.inputs()
        with self.assertRaisesRegex(ValueError, "rare"):
            prepare(people, {k: {"DEMO0001"} for k in hits}, g)

    def test_site_defines_label(self):
        g, people, hits = self.inputs()
        biased = {k: (site, int(site == "S001")) for k, (site, y) in people.items()}
        self.assertRaises(ValueError, prepare, biased, hits, g)

    def test_reuses_benchmark_predictions(self):
        g, people, hits = self.inputs()
        study = prepare(people, hits, g)
        with threadpool_limits(limits=1):
            predicted = _predict(study.prepare())
            legacy = score(study, full=False)[0][10]
        for k in ARMS:
            np.testing.assert_allclose(predicted[k], legacy[k], rtol=0, atol=1e-12)

    def test_reject_unlisted_file_or_directory(self):
        (self.root / "SHA256SUMS").touch()
        (self.root / "README.md").touch()
        inventory(self.root, {"README.md"})
        self.folder.mkdir()
        self.assertRaises(ValueError, inventory, self.root, {"README.md"})
        self.folder.rmdir()
        (self.root / "extra.md").touch()
        self.assertRaises(ValueError, inventory, self.root, {"README.md"})

    def test_temporary_directory_with_linked_parent(self):
        link = self.root / "linked"
        destination = self.root / "actual"
        destination.mkdir()
        try:
            link.symlink_to(destination, target_is_directory=True)
        except (OSError, NotImplementedError):
            self.skipTest("File symlinks unavailable")
        with patch("tempfile.tempdir", str(link)):
            self.assertEqual(demo("OV")["mode"], "synthetic")
