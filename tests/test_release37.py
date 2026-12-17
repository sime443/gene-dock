"""Offline smoke tests for the V3.7 guide, statuses and local interval rules."""
import contextlib
from dataclasses import replace
from io import StringIO
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from genedock import ROOT
from genedock.__main__ import main
from genedock.readiness import inspect
from genedock.reference_files import SOURCES
from genedock.studies import analysis, adaptive
from genedock.studies.notice import coverage_notice
from test_workflow import fixture


class ReleaseChecks(unittest.TestCase):
    def test_configuration_inventory_offline_and_safe(self):
        with TemporaryDirectory() as d, patch.dict(os.environ, {}, clear=True), \
                patch("socket.socket", side_effect=AssertionError("Unexpected network access")):
            private = Path(d)/"private-folder"
            private.mkdir()
            missing = "\n".join(inspect(private))
            for name,_ in SOURCES.values():
                self.assertIn(name, missing)
            self.assertIn("GENE_DOCK_GRAPH", missing)
            self.assertNotIn("private-folder", missing)
            name, _ = SOURCES["aliases"]
            (private/name).write_bytes(b'fictional')
            self.assertIn(name+" · digest mismatch", inspect(private))

    def test_private_path_is_omitted_from_failure(self):
        out = StringIO()
        with patch.dict(os.environ, {"GENE_DOCK_GRAPH":"fictional-clinic",
                                     "GENE_DOCK_GRAPH_SHA256":"a"*64}), \
                patch.object(sys,"argv",["genedock","check-setup"]),contextlib.redirect_stdout(out):
            main()
        self.assertIn("Graph verification failed", out.getvalue())
        self.assertNotIn("fictional-clinic", out.getvalue())

    def test_cli_notices_separate_unavailable_from_zero(self):
        def line(n):
            return coverage_notice({"coverage.csv":f"pairs,supported_pairs\n1280,{n}\n"})
        self.assertIn("unavailable",line(0))
        self.assertIn("Partial fallback",line(456))
        self.assertIn("all 1,280 pairs",line(1280))
        for n in [-1,1281]:
            with self.assertRaises(ValueError):
                line(n)

    def test_fixed_and_adaptive_local_outputs_unchanged_after_recoding(self):
        graph,cohort,_,_=fixture()
        for n in (5,8):
            labels = np.repeat(np.arange(n),160//n)
            def run(site):
                study = analysis.ProjectStudy(replace(cohort, site=site),graph)
                return (analysis.evaluate(study,"OV",mode="research"),
                        adaptive.evaluate(study,"OV",mode="research"))
            self.assertEqual(run(labels),run(n-1-labels))

    def test_offline_report_distinguishes_decisions_and_pairs(self):
        page = (ROOT/"audit"/"results"/"index.html").read_text(encoding="utf-8")
        for phrase in ("Adaptive minus Reference","−146","−73","3 of 13 scoring sites",
                       "2,308 pairs","0.50953 / 0.54116","0.55503","Selection unavailable",
                       "No independent prostate cohort was scored"):
            self.assertIn(phrase,page)
        for pattern in ("<script","http://","https://","<iframe","file:"):
            self.assertNotIn(pattern,page)


if __name__ == "__main__":
    unittest.main()
