"""Check the portable study report using only synthetic aggregates."""

import csv
import json
import unittest
from unittest.mock import patch

from genedock import ARMS, CONTRASTS
from genedock.studies.reports import render


class StudyReports(unittest.TestCase):
    def setUp(self):
        scores = dict(anchor=0.543, direct=0.600, graph=0.543, diagonal=0.560)
        pairs = {k: dict(delta=round(scores[a] - scores[b], 3), fixed_95=[-0.08, 0.09])
                 for k, (a, b) in CONTRASTS.items()}
        self.data = dict(schema=1, project="LUAD", mode="synthetic", models=scores, comparisons=pairs)

    def test_deterministic_files(self):
        data = json.loads(json.dumps(self.data, sort_keys=True))
        files = render(self.data)
        self.assertEqual(set(files), {"summary.json", "models.csv", "comparisons.csv", "index.html"})
        self.assertEqual(files, render(data))
        self.assertEqual(json.loads(files["summary.json"]), data)
        for text in files.values():
            self.assertTrue(text.encode("utf-8").endswith(b"\n"))
            self.assertNotIn("\r", text)

    def test_tables_and_offline_page(self):
        self.data["comparisons"]["graph_added"]["delta"] = -0.0
        for mode, notice in (("synthetic", "Simulated data"), ("research", "Exploratory research")):
            with self.subTest(mode=mode), patch("socket.socket", side_effect=AssertionError):
                files = render(dict(self.data, mode=mode))
                models = list(csv.reader(files["models.csv"].splitlines()))
                pairs = list(csv.reader(files["comparisons.csv"].splitlines()))
                self.assertEqual(models[0], ["project", "mode", "model", "within_site_auroc"])
                self.assertEqual(pairs[0], ["project", "mode", "comparison", "first", "second",
                                            "delta", "fixed_low", "fixed_high"])
                self.assertEqual(len(models), 5)
                self.assertEqual(len(pairs), 6)
                for row, key in zip(models[1:], ARMS):
                    self.assertEqual(row[:3], ["LUAD", mode, key])
                    self.assertEqual(float(row[3]), self.data["models"][key])
                for row, (key, arms) in zip(pairs[1:], CONTRASTS.items()):
                    self.assertEqual(row[:5], ["LUAD", mode, key, *arms])
                    pair = self.data["comparisons"][key]
                    self.assertEqual(list(map(float, row[5:])), [pair["delta"], *pair["fixed_95"]])
                page = files["index.html"]
                self.assertIn(notice, page)
                for text in ("<script", "http:", "https:", "<iframe", "<img", "<form",
                             "+0.000", "-0.000", "−0.000"):
                    self.assertNotIn(text, page.lower())

    def test_independent_rounding(self):
        row = self.data["comparisons"]["direct_added"]
        row["delta"] = 0.056
        render(self.data)
        row["delta"] = 0.055
        self.assertRaises(ValueError, render, self.data)

    def test_reject_unexpected_fields_and_invalid_numbers(self):
        models = self.data["models"]
        pairs = self.data["comparisons"]
        row = pairs["direct_added"]
        for record, key, values in (
            (self.data, "schema", [2, True, 1.0]),
            (self.data, "project", ["ZZZZ", "=LUAD", None]),
            (self.data, "mode", ["custom", "<script>", []]),
            (self.data, "sample", [5]),
            (models, "other", [0.5]),
            (models, "anchor", [True, "0.543", -0.001, 1.001, 0.5431, float("nan")]),
            (pairs, "extra", [row]),
            (row, "label", ["private"]),
            (row, "delta", [0.0571, float("inf")]),
            (row, "fixed_95", [[0.0], (0.0, 0.1), [0.1, 0.0], [-1.001, 0.2], [0.0, 0.1234],
                               [False, 0.1], [0.0, float("nan")]]),
        ):
            for value in values:
                with self.subTest(key=key, value=value), patch.dict(record, {key: value}):
                    self.assertRaises(ValueError, render, self.data)
        for record in (self.data, models, pairs, row):
            with patch.dict(record):
                record.popitem()
                self.assertRaises(ValueError, render, self.data)
