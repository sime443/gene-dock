"""Aggregate-only series exports and frozen numerical checks."""

import csv
import io
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from genedock import load
from genedock.series import PROJECTS, TRANSFER, design
from genedock.series.__main__ import main
from genedock.series.results import OUT, render, validate, verify


class SeriesResults(unittest.TestCase):
    def setUp(self):
        self.obj = load(OUT / "summary.json")

    def test_regenerate_and_counts(self):
        self.assertEqual(verify(), 5)
        self.assertEqual(tuple(design()["questions"]), PROJECTS)
        self.assertEqual(sum(self.obj[k]["flow"]["eligible"] for k in PROJECTS), 2094)
        self.assertIsNone(self.obj["READ"]["result"])
        self.assertEqual(self.obj[TRANSFER]["result"]["sample"]["paired_people"], 140)
        files = render(self.obj)
        for name, length in (("flow", 7), ("models", 24), ("comparisons", 30)):
            rows = list(csv.reader(io.StringIO(files[name + ".csv"])))
            self.assertEqual(len(rows), length + 1)
            self.assertTrue(all(len(row) == len(rows[0]) for row in rows))
        self.assertNotIn("<script", files["index.html"].lower())
        self.assertNotIn("https://", files["index.html"].lower())

    def test_unexpected_fields_fail_closed(self):
        self.obj["OV"]["result"]["sample"]["unlisted"] = "sensitive"
        with self.assertRaises(ValueError):
            render(self.obj)

    def test_mismatch_rejected(self):
        self.obj["PAAD"]["result"]["models"]["graph"]["points"] += 0.5
        with self.assertRaises(ValueError):
            validate(self.obj)

    def test_incomplete_deletion_set(self):
        r = self.obj["PAAD"]["result"]
        self.assertEqual(r["valid_deletions"], 7)
        r["comparisons"]["direct_added"]["refit_95"] = [0.0, 0.1]
        with self.assertRaises(ValueError):
            validate(self.obj)

    def test_signs_and_weighting(self):
        for code in ("LUAD", "COAD", "PRAD", "OV"):
            v = self.obj[code]["result"]["comparisons"]["direct_added"]
            self.assertLess(v["refit_95"][0], 0)
            self.assertGreater(v["refit_95"][1], 0)
            self.assertLess(v["equal"], 0)
            self.assertEqual(v["delta"] > 0, code != "OV")

    def test_cli_reproduction_without_raw_data(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp).resolve() / "result"
            with patch("sys.argv", ["series", "tables", str(path)]), patch("builtins.print"):
                main()
            for f in OUT.iterdir():
                self.assertEqual(f.read_bytes(), (path / f.name).read_bytes())

    def test_cli_refuses_to_export_different_results(self):
        self.obj["COAD"]["result"]["sample"]["pairs"] -= 1
        with TemporaryDirectory() as tmp:
            path = Path(tmp).resolve() / "result"
            with patch("sys.argv", ["series", "run", tmp, str(path)]), \
                    patch("genedock.series.analysis.run", return_value=self.obj), \
                    patch("sys.stderr", io.StringIO()), self.assertRaises(SystemExit):
                main()
            self.assertFalse(path.exists())
