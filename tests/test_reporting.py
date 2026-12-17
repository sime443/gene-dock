"""Tests for the aggregate export contract."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from genedock import ROOT, load
from genedock.__main__ import export
from genedock.reporting import passes, project, require_size, validate
from genedock.tables import render


class Reports(unittest.TestCase):
    def setUp(self):
        self.data = load(ROOT / "results" / "summary.json")

    def test_round_trip(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "test"
            export(self.data, out)
            expected = ROOT / "results"
            self.assertEqual({p.name for p in out.iterdir()}, {p.name for p in expected.iterdir()})
            for item in out.iterdir():
                self.assertEqual(item.read_bytes(), (expected / item.name).read_bytes())
            self.assertRaises(ValueError, export, self.data, out)

    def test_screen(self):
        validate(self.data)
        self.assertFalse(passes(self.data, "direct"))
        self.assertFalse(passes(self.data, "graph"))

    def test_reject_unexpected_metrics_before_writing(self):
        self.data["models"]["graph"]["extra"] = [1, 2, 3]
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "bad"
            self.assertRaises(ValueError, export, self.data, out)
            self.assertFalse(out.exists())

    def test_reject_extra_population(self):
        self.data["second"] = dict(self.data["sample"])
        self.assertRaises(ValueError, render, self.data)

    def test_reject_small_denominator(self):
        self.data["sample"]["people"] = 1
        self.assertRaises(ValueError, require_size, self.data)
        self.assertRaises(ValueError, project, {"benchmark": {"mixed": self.data}})
        self.assertRaises(ValueError, render, self.data)

    def test_reject_additional_digits(self):
        self.data["models"]["anchor"]["ap"] = 0.123456
        self.assertRaises(ValueError, validate, self.data)

    def test_reject_reversed_interval(self):
        self.data["refit"]["direct_added"].reverse()
        self.assertRaises(ValueError, render, self.data)

    def test_reject_inconsistent_scores(self):
        self.data["models"]["graph"]["points"] += 1
        self.assertRaises(ValueError, validate, self.data)

    def test_reject_nonfinite_value(self):
        self.data["weights"]["zero"]["delta"] = float("nan")
        self.assertRaises(ValueError, validate, self.data)

    def test_offline_report(self):
        with patch("socket.socket", side_effect=AssertionError):
            page = render(self.data)["index.html"]
        for text in ("<script", "http:", "https:", "<iframe", "<img", "<form"):
            self.assertNotIn(text, page.lower())
