"""V3.4 guard, arithmetic and runner tests. All source rows are invented."""

from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from genedock import ROOT
from genedock.adaptive import __main__ as command
from genedock.adaptive import analysis, results, run as runner
from genedock.adaptive.preflight import separate_roots
from genedock.cohort import Cohort
from genedock.series import PROJECTS
from test_workflow import fixture


class InputGuards(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.a, self.b = self.root / "one", self.root / "two"
        self.a.mkdir()
        self.b.mkdir()

    def test_cli_rejects_nested_outputs_before_work(self):
        self.addCleanup(os.umask, os.umask(0o077))
        for target in (self.a / "result", self.b / "missing" / "result",
                       self.b / ".." / "one" / "result", self.b):
            args = ["adaptive", "run", str(self.a), str(self.b), str(target)]
            with self.subTest(target=target), patch.object(sys, "argv", args), \
                    patch.object(command, "verify") as check_files, \
                    patch.object(runner, "run") as fit, redirect_stderr(StringIO()) as stream:
                with self.assertRaises(SystemExit) as err:
                    command.main()
                self.assertEqual(err.exception.code, 2)
                self.assertIn("Keep the input and output directories separate", stream.getvalue())
                check_files.assert_not_called()
                fit.assert_not_called()
        self.assertEqual(list(self.a.iterdir()), [])
        self.assertEqual(list(self.b.iterdir()), [])

    def test_older_replays_reject_nested_outputs_without_loading_numerical_libraries(self):
        target = self.a / "results"
        for module, action in (("genedock", "all"), ("genedock.series", "run"),
                               ("genedock.diagnostics", "run")):
            with self.subTest(module=module):
                args = [sys.executable, "-BS", "-m", module, action, str(self.a), str(target)]
                outcome = subprocess.run(args, cwd=ROOT, capture_output=True, text=True)
                self.assertEqual(outcome.returncode, 2)
                self.assertIn("Keep the input and output directories separate", outcome.stderr)
                self.assertFalse(target.exists())

    def test_overlapping_inputs_and_file_parents(self):
        with self.assertRaisesRegex(ValueError, "separate"):
            runner.read_studies(self.a, self.a / "other")
        blocked = self.root / "file"
        blocked.touch()
        with self.assertRaisesRegex(ValueError, "parents"):
            separate_roots(self.a, self.b, blocked / "report")
        separate_roots(self.a, self.b, self.root / "sibling" / "report")

    def test_invalid_external_folder_prevents_work(self):
        with patch.object(runner, "graph") as graph, patch.object(runner, "operators") as ops, \
                patch.object(runner, "evaluate") as fit:
            with self.assertRaisesRegex(ValueError, "CPTAC"):
                runner.run(self.a, self.b)
            graph.assert_not_called()
            ops.assert_not_called()
            fit.assert_not_called()

    def test_distinct_participants_across_all_six_inputs(self):
        tag = "synthetic-private-label"

        def select(folder, code):
            key = tag if code in (PROJECTS[0], PROJECTS[-1]) else code
            return SimpleNamespace(people={key: ("example", 0)})

        previous = {k: {"flow": {"eligible": 1}} for k in PROJECTS}
        with patch.object(runner, "read_external", return_value={}), \
                patch.object(runner, "load", return_value=previous), \
                patch.object(runner, "read_selection", side_effect=select) as loader, \
                patch.object(runner, "graph") as graph:
            with self.assertRaisesRegex(ValueError, "overlap") as err:
                runner.run(self.a, self.b)
            self.assertEqual(loader.call_count, 6)
            self.assertNotIn(tag, str(err.exception))
            graph.assert_not_called()


class CrossChecks(unittest.TestCase):
    def setUp(self):
        self.data, self.diag = results.reference()

    def test_support_requires_pairs_and_informative_sites_together(self):
        s = self.data["studies"]["PRAD"]["support"]
        for change in (dict(supported_informative=0), dict(supported_splits=2),
                       dict(supported_pairs=0), dict(supported_pairs=100),
                       dict(supported_pairs=s["pairs"]+1)):
            with patch.dict(s, change), self.assertRaises(ValueError):
                results.validate(self.data, self.diag)

    def test_single_transfer_choice_requires_same_score(self):
        row = self.data["studies"]["COAD_READ"]
        results.validate_support(row["support"], transfer=True)
        self.assertGreater(row["support"]["informative"], 1)
        choices = row["choices"]["adaptive"]
        choices["anchor"], choices["gene_physical"] = choices["gene_physical"], choices["anchor"]
        with self.assertRaisesRegex(ValueError, "Single recipe"):
            results.validate(self.data, self.diag)

    def test_partial_fallback_and_unscored_splits(self):
        self.assertEqual(results.selection_status(self.data["studies"]["PAAD"]["support"]),
                         "fallback_only")
        support = dict(splits=6, supported_splits=4, informative=4, supported_informative=3,
                       pairs=50, supported_pairs=40)
        results.validate_support(support)
        self.assertEqual(results.selection_status(support), "partial_fallback")
        support.update(supported_informative=4, supported_pairs=50)
        results.validate_support(support)
        self.assertEqual(results.selection_status(support), "supported")

    def test_fallback_and_anchor_count_as_one_effective_model(self):
        row = self.data["studies"]["PAAD"]
        split, benefit = row["support"], row["choices"]
        split.update(supported_informative=1, supported_pairs=4)
        for which in benefit.values():
            which["anchor"]["pairs"] = 4
            which["fallback"]["pairs"] -= 4
        results.validate(self.data, self.diag)
        row["models"]["adaptive"] = row["models"]["graph"]
        with self.assertRaisesRegex(ValueError, "Single recipe"):
            results.validate_choices(benefit, split, row["models"])

    def test_nested_choice_cannot_invent_shared_decision(self):
        row = self.data["studies"]["LUAD"]
        choices = row["choices"]["adaptive"]
        choices["anchor"]["pairs"] -= 1
        choices["genes"]["pairs"] += 1
        with self.assertRaisesRegex(ValueError, "Shared menu"):
            results.validate(self.data, self.diag)

    def test_unchanged_rankings_do_not_allow_nonzero_interval(self):
        row = self.data["studies"]["PAAD"]
        row["differences"]["primary"]["fixed"][1] = 0.05
        with self.assertRaisesRegex(ValueError, "Unchanged rankings"):
            results.validate(self.data, self.diag)

    def test_movement_impossible_for_identical_source_choices(self):
        row = self.data["external"]["LUAD"]
        row["differences"]["primary"].update(gained=1, lost=1)
        with self.assertRaisesRegex(ValueError, "Shared source"):
            results.validate(self.data, self.diag)


class SyntheticReplay(unittest.TestCase):
    """Exercise both worker modes through selection, transfer, scoring and controls."""

    def test_worker_counts_agree(self):
        g, c, _, _ = fixture()

        def select(folder, code):
            # 8 sites of 17 leave 102 for an inner training fit. The remaining
            # 24 observations form three balanced transfer target sites.
            test = code in ("READ", "external")
            sl = slice(136, 160) if test else slice(136)
            sites = np.repeat(np.arange(3), 8) if test else np.repeat(np.arange(8), 17)
            cohort = Cohort(c.x[sl], c.y[sl], sites, c.loss[sl])
            people = {(code, i): ((code, int(s)), int(y))
                      for i, (s, y) in enumerate(zip(sites, cohort.y, strict=True))}
            return SimpleNamespace(people=people, cohort=lambda _: cohort)

        def sample(n, pairs):
            return {"people": n, "paired_people": n, "pairs": pairs}

        prior = {k: {"flow": {"eligible": 24 if k == "READ" else 136},
                     "result": {"sample": sample(136, 576)}} for k in PROJECTS}
        prior["COAD_READ"] = {"result": {"sample": sample(24, 48)}}
        old = {k: {"models": {}} for k in runner.CODES}

        def earlier(path):
            return prior if path.parent == analysis.SERIES else old

        external = {k: select(None, "external") for k in results.TARGETS}
        with patch.object(runner, "graph", return_value=g), \
                patch.object(runner, "read_selection", side_effect=select) as read, \
                patch.object(runner, "read_external", return_value=external), \
                patch.object(runner, "load", side_effect=earlier), \
                patch.object(analysis, "load", side_effect=earlier), redirect_stdout(StringIO()):
            one = runner.run("synthetic-one", "synthetic-two", jobs=1)
            two = runner.run("synthetic-one", "synthetic-two", jobs=2)
            self.assertEqual(read.call_count, 2*len(PROJECTS))
        self.assertEqual(one, two)
        data, diag = one
        self.assertEqual(len(data["controls"]), runner.DRAWS)
        self.assertEqual(len(diag), 8)
        for row in data["studies"].values():
            self.assertEqual(results.selection_status(row["support"]), "supported")
            self.assertEqual(row["support"]["pairs"], row["support"]["supported_pairs"])
        for row in data["external"].values():
            self.assertEqual(row["pairs"], 144)


if __name__ == "__main__":
    unittest.main()
