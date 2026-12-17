"""Aggregate arithmetic, model support, frozen reporting and CLI boundaries."""

import csv
from io import StringIO
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from genedock import ROOT
from genedock.adaptive import CODES, OUT
from genedock.adaptive.results import (entries, graph_pairs, network, reference, render,
                                       validate, verify)
from genedock.adaptive.sensitivity import sharpen


class FrozenTests(unittest.TestCase):
    def setUp(self):
        self.data, self.diag = reference()

    def test_conditional_reports(self):
        self.assertEqual(10, verify())
        files = render(self.data, self.diag)
        self.assertIn("default-src 'none'", files["index.html"])
        self.assertNotIn("<script", files["index.html"].lower())
        for name, count in (("scores", 120), ("comparisons", 120), ("choices", 168),
                            ("networks", 120), ("sensitivity", 8), ("external", 2), ("coverage", 6)):
            rows = list(csv.DictReader(StringIO(files[name + ".csv"])))
            self.assertEqual(count, len(rows))
            self.assertTrue(all(None not in row and None not in row.values() for row in rows))

    def test_no_participant_fields(self):
        self.data["external"]["LUAD"]["sample"] = "unused"
        with self.assertRaises(ValueError):
            render(self.data, self.diag)

    def test_comparison_and_control_guard(self):
        r = self.data["studies"]["PRAD"]
        d = r["differences"]["primary"]
        with patch.dict(d, lost=d["lost"] + 1):
            with self.assertRaises(ValueError):
                validate(self.data, self.diag)
        v = self.data["controls"][3]
        for change in ({"draw": 2}, {"scores": {}}, {"physical": {"active": 5, "moved": 6}}):
            with patch.dict(v, change):
                with self.assertRaises(ValueError):
                    validate(self.data, self.diag)
        with patch.dict(self.data["observed"]["OV"], equal=float("nan")):
            with self.assertRaises(ValueError):
                validate(self.data, self.diag)

    def test_choice_and_target_guard(self):
        r = self.data["studies"]["PAAD"]
        self.assertEqual(0, r["support"]["supported_pairs"])
        self.assertEqual(0, graph_pairs(r))
        self.assertEqual(r["support"]["pairs"], r["choices"]["adaptive"]["fallback"]["pairs"])
        for obj, change in ((r["support"], {"supported_pairs": 1}),
                            (self.data["external"]["LUAD"], {"adaptive": "graph"}),
                            (self.diag["COAD_READ"], {"pairs": 2})):
            with patch.dict(obj, change):
                with self.assertRaises(ValueError):
                    validate(self.data, self.diag)

    def test_order_and_counts(self):
        self.assertEqual([network(self.data, k)[-1] for k in CODES], [4, 1, 8, 9, 16, 17])
        for name, row, _, _ in entries(self.data):
            self.assertLessEqual(abs(self.diag[name]["points"] - row["models"]["squared"]["points"]), 2)
        for row in self.data["external"].values():
            self.assertEqual(row["adaptive"], row["reference"])
            self.assertEqual(row["differences"]["primary"]["fixed"], [0, 0])

    def test_sharpen_restores_one_layer_diagonal(self):
        g = np.array([[1., .3, 0], [.3, .5, 0], [0, 0, 0]])
        backup = g.copy()
        q = sharpen(g)
        np.testing.assert_array_equal(np.diag(q), np.diag(g))
        self.assertAlmostEqual(q[1, 0], .09)
        self.assertTrue(np.all(np.linalg.eigvalsh(q) >= -1e-12))
        np.testing.assert_array_equal(g, backup)

    def test_external_table_target_only(self):
        cmd = [sys.executable, "-BS", "-m", "genedock.adaptive", "tables"]
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "result"
            subprocess.run(cmd + [str(target)], cwd=ROOT, capture_output=True, check=True)
            self.assertEqual({p.name: p.read_bytes() for p in OUT.iterdir()},
                             {p.name: p.read_bytes() for p in target.iterdir()})
            for bad in (target, ROOT / "adaptive" / "blocked"):
                result = subprocess.run(cmd + [str(bad)], cwd=ROOT, capture_output=True)
                self.assertNotEqual(result.returncode, 0)
            self.assertFalse((ROOT / "adaptive" / "blocked").exists())


if __name__ == "__main__":
    unittest.main()
