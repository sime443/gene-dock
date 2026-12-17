"""Release-level diagnostic arithmetic, output restrictions and offline commands."""

import csv
import io
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from genedock import load
from genedock.diagnostics import ARMS, CODES, COMPARISONS, OUT
from genedock.diagnostics.__main__ import main
from genedock.diagnostics.results import render, validate, verify


class DiagnosticResults(unittest.TestCase):
    def setUp(self):
        self.data = load(OUT / "summary.json")

    def test_rebuild_without_inputs(self):
        self.assertEqual(verify(), 7)
        with TemporaryDirectory() as tmp:
            path = Path(tmp).resolve() / "check"
            with patch("sys.argv", ["diagnostics", "tables", str(path)]), patch("builtins.print"):
                main()
            self.assertEqual({f.name: f.read_bytes() for f in OUT.iterdir()},
                             {f.name: f.read_bytes() for f in path.iterdir()})

    def test_public_fields_only(self):
        self.data["OV"]["coverage"]["other"] = 0
        with self.assertRaises(ValueError):
            render(self.data)

    def test_reject_changed_model_and_pair_points(self):
        self.data["COAD"]["models"]["path"]["points"] += 1
        with self.assertRaises(ValueError):
            validate(self.data)
        self.data["COAD"]["models"]["path"]["points"] -= 1
        self.data["PAAD"]["differences"]["propagation"]["lost"] = 0
        with self.assertRaises(ValueError):
            validate(self.data)

    def test_suppress_incomplete_intervals(self):
        self.data["PAAD"]["refit"]["interval"] = [0, 0]
        with self.assertRaises(ValueError):
            validate(self.data)

    def test_accounting_identities(self):
        for row in self.data.values():
            def net(key):
                item = row["differences"][key]
                return item["gained"] - item["lost"]
            self.assertEqual(net("total"), net("fallback") + net("replace_genes") + net("propagation"))
            self.assertEqual(net("total"), net("fallback") + net("partial_walk") + net("replace_after_walk"))
            self.assertEqual(net("graph_gain"), net("fit_shift") + net("seen_term") + net("unseen_term"))
            self.assertEqual(net("graph_gain"), net("path_gain") + net("propagation"))
            self.assertEqual(net("held_out_term"), net("seen_term") + net("unseen_term"))

    def test_statements_in_report(self):
        self.assertEqual(len(ARMS), 19)
        self.assertEqual(len(COMPARISONS), 27)
        positive, intervals = 0, 0
        for row in self.data.values():
            positive += int(row["differences"]["propagation"]["delta"] > 0)
            r = row["refit"]
            if r and r["interval"]:
                self.assertLess(r["interval"][0], 0)
                self.assertGreater(r["interval"][1], 0)
                intervals += 1
            s = row["shuffle"]
            self.assertLessEqual(s["low"], s["observed"])
            self.assertGreaterEqual(s["high"], s["observed"])
        self.assertEqual((positive, intervals), (4, 4))
        for code in ("OV", "PAAD", "COAD_READ"):
            d = self.data[code]["differences"]
            self.assertLess(d["graph_gain"]["delta"], d["quarter_gain"]["delta"])
            self.assertLess(d["quarter_gain"]["delta"], 0)
            self.assertLess(d["trim_gain"]["delta"], 0)

    def test_complete_tables_and_offline_report(self):
        files = render(self.data)
        for key, per in (("models", len(ARMS)), ("differences", len(COMPARISONS)),
                         ("shuffle", 1), ("refits", 1), ("coverage", 1)):
            rows = list(csv.reader(io.StringIO(files[key + ".csv"])))
            self.assertEqual(len(rows), per * len(CODES) + 1)
            self.assertTrue(all(len(x) == len(rows[0]) for x in rows))
        html = files["index.html"].lower()
        self.assertNotIn("<script", html)
        self.assertNotIn("https://", html)
        self.assertEqual(html.count("<article"), len(CODES))

    def test_stop_before_export_on_mismatch(self):
        self.data["OV"]["shuffle"]["median"] = -1
        with TemporaryDirectory() as tmp:
            path = Path(tmp).resolve() / "check"
            with patch("sys.argv", ["diagnostics", "run", tmp, str(path)]), \
                    patch("genedock.diagnostics.analysis.run", return_value=self.data), \
                    patch("sys.stderr", io.StringIO()), self.assertRaises(SystemExit):
                main()
            self.assertFalse(path.exists())
