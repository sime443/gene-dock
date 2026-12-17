"""Exercise pre-fit feasibility independently of scoring, using fictional inputs."""

import contextlib
from dataclasses import replace
import io
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from genedock.__main__ import main
from genedock.studies import adaptive
from genedock.studies.analysis import ProjectStudy, prepare
from genedock.studies.inputs import read_inputs, seal
from genedock.studies.preflight import describe, forecast
from genedock.studies.synthetic import fixture
from genedock.studies.workspace import write_new


def command(*parts):
    with patch.object(sys, "argv", ["genedock", "studies", *map(str, parts)]), \
            patch("socket.socket", side_effect=AssertionError("Unexpected network access")):
        main()


class SelectionForecast(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def synthetic(self, sizes, name="synthetic", *, dropout=False, extra=0):
        g, source = fixture("OV")
        # Every nonempty profile has one common and one unique feature.
        roster = ["person_id,project,site,label"]
        features = ["person_id,gene"]
        for index in range(extra):
            # Unmapped rows still contribute to the frequency denominator.
            roster.append(f"P{index+1:06d},OV,S001,0")
        i = extra
        for site, size in enumerate(sizes, 2):
            for offset in range(size):
                i += 1
                pid = f"P{i:06d}"
                label = 0 if dropout and site < 4 else offset % 2
                roster.append(f"{pid},OV,S{site:03d},{label}")
                if not (dropout and site == 2):
                    features.extend([f"{pid},DEMO0000", f"{pid},DEMO{i:04d}"])
        source.update({"participants.csv": "\n".join(roster)+"\n",
                       "hits.csv": "\n".join(features)+"\n"})
        folder = self.root / name
        write_new(folder, source)
        seal(folder, "OV")
        study = prepare(*read_inputs(folder, "OV"), g)
        return study, folder

    def assert_parity(self, study, status):
        report = forecast(study)
        fitted = adaptive.evaluate(study, "OV")
        self.assertEqual(report["status"], status)
        self.assertEqual(status, fitted["status"])
        self.assertEqual({k:report[k] for k in fitted["support"]}, fitted["support"])
        return report

    def test_fictional_roster_200_people_score_800_pairs(self):
        study, folder = self.synthetic([20]*10, dropout=True)
        report = self.assert_parity(study, "supported")
        self.assertEqual(report["pairs"], 800)
        self.assertEqual(report["informative"], 8)
        self.assertEqual(report["splits"], 9)
        self.assertFalse(report["reasons"])
        buf = io.StringIO()
        with patch("genedock.cohort.graph", return_value=study.g), contextlib.redirect_stdout(buf):
            command("check", "OV", folder, "--with-graph")
        text = buf.getvalue()
        self.assertIn("entered 200, mapped 180, mixed 180, scoring 160", text)
        self.assertIn("20 without supplied hits", text)
        self.assertIn("20 without an opposite label", text)
        self.assertNotRegex(text, r"S\d{3}|P\d{6}|K[0-9a-f]{12}|Synthetic group")

    def test_five_sites_1280_pairs_no_inner_support(self):
        study, _ = self.synthetic([32]*5)
        result = self.assert_parity(study, "fallback_only")
        self.assertIn("small", result["reasons"])
        self.assertEqual(result["min_train"], 96)
        self.assertIn("0/1280 pairs", describe(result))
        self.assertIn("Selection unavailable", describe(result))

    def test_partial_support_counts_pairs_and_sites(self):
        study, _ = self.synthetic([32,32,24,24,24,24])
        report = self.assert_parity(study, "partial_fallback")
        self.assertEqual(report["supported_pairs"], 576)
        self.assertEqual(report["supported_informative"], 4)
        self.assertIn("512 pairs would use baseline fallback", describe(report))

    def test_exact_frequency_boundary_includes_all_eligible_profiles(self):
        for extra, status in [(4, "fallback_only"), (5, "supported")]:
            with self.subTest(extra=extra):
                study, _ = self.synthetic([32]*5, name=f"boundary{extra}", extra=extra)
                result = self.assert_parity(study, status)
                self.assertEqual(result["min_train"], 96+extra)
                self.assertEqual(result["splits"], 5)

    def test_no_pair_decisions_cannot_mask_inner_site_shortfall(self):
        base, _ = self.synthetic([20]*8)
        labels = base.c.y.copy()
        labels[60:] = 0
        study = ProjectStudy(replace(base.c, y=labels), base.g)
        result = self.assert_parity(study, "fallback_only")
        self.assertEqual(result["supported_splits"], 5)
        self.assertEqual(result["supported_informative"], 0)
        self.assertEqual(result["reasons"], ["sites"])

    def test_inner_class_support_is_counted_in_people(self):
        base, _ = self.synthetic([20]*8)
        labels = np.zeros_like(base.c.y)
        labels[::20] = 1
        labels[[1, 21]] = 1
        study = ProjectStudy(replace(base.c, y=labels), base.g)
        result = self.assert_parity(study, "fallback_only")
        self.assertEqual(result["reasons"], ["people"])

    def test_cli_check_never_fits_or_prints_private_values(self):
        study, folder = self.synthetic([32]*5)
        with patch("genedock.cohort.graph", return_value=study.g), \
                patch("genedock.adaptive.selection.fit", side_effect=AssertionError), \
                patch("genedock.series.analysis.operators", side_effect=AssertionError), \
                patch("genedock.engine.Study.prepare", side_effect=AssertionError):
            for method in ("all", "fixed", "adaptive", "robustness", "shift"):
                buf = io.StringIO()
                opts = [] if method == "all" else ["--method", method]
                with contextlib.redirect_stdout(buf):
                    command("check", "OV", folder, "--with-graph", *opts)
                text = buf.getvalue()
                self.assertIn("outer folds verified", text)
                self.assertIn("Fixed models ready for 1280 pairs", text)
                if method == "fixed":
                    self.assertNotIn("selection support", text)
                else:
                    self.assertIn("0/1280 pairs", text)
                    self.assertIn("96 eligible people", text)
                    self.assertIn("1%", text)
                self.assertNotIn(str(self.root), text)
                self.assertNotRegex(text, r"S\d{3}|P\d{6}|DEMO\d|Synthetic group")
        self.assertEqual(list(self.root.iterdir()), [folder])

    def test_plain_check_avoids_graph_and_method_requires_it(self):
        _, folder = self.synthetic([32]*5)
        buf = io.StringIO()
        with patch("genedock.cohort.graph", side_effect=AssertionError), \
                contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            command("check", "OV", folder)
            with self.assertRaises(SystemExit):
                command("check", "OV", folder, "--method", "shift")
        self.assertIn("remain unchecked", buf.getvalue())
        self.assertIn("Use --with-graph", buf.getvalue())

    def test_cli_adaptive_warns_before_fit_and_rejects_support_drift(self):
        study, folder = self.synthetic([32]*5)
        out = self.root / "out"
        buf = io.StringIO()

        def drift(*args, **kwargs):
            self.assertIn("Selection unavailable", buf.getvalue())
            return {"status":"supported"}

        with patch("genedock.cohort.graph", return_value=study.g), \
                patch("genedock.studies.adaptive.evaluate", side_effect=drift), \
                contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
            with self.assertRaises(SystemExit):
                command("run", "OV", folder, out, "--adaptive")
        self.assertIn("differs from the preflight", buf.getvalue())
        self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
