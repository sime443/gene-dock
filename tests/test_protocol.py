"""Exercise both prostate command paths with invented cohorts and a toy graph."""

from contextlib import contextmanager, redirect_stderr, redirect_stdout
from dataclasses import replace
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from genedock import validation
from genedock.series.selection import Selection
from genedock.series.sources import sources
from genedock.studies.inputs import read_study, seal
from genedock.studies.synthetic import fixture
from genedock.studies.workspace import definition, write_new


class ProstateProtocol(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.plan = self.root / "plan"
        self.source = self.root / "source"
        self.target = self.root / "target"
        self.result = self.root / "results"
        self.spec = self.plan / "protocol.json"
        self.pin = self.plan / "protocol.sha256"
        self.binding = self.plan / "binding.json"
        self.digest = self.plan / "binding.sha256"
        self.source.mkdir()
        # The command normally runs in its own interpreter.
        self.addCleanup(os.umask, os.umask(0o077))

    def invoke(self, *args, invalid=False):
        stream = io.StringIO()
        with patch.object(sys, "argv", ["validation", *map(str, args)]), \
                redirect_stderr(stream), redirect_stdout(stream):
            if invalid:
                with self.assertRaises(SystemExit) as error:
                    validation.main()
                self.assertEqual(error.exception.code, 2)
            else:
                validation.main()
        log = stream.getvalue()
        self.assertNotIn(str(self.root), log)
        self.assertNotIn("PRIVATE-REVIEW", log)
        return log

    def prepare_plan(self, lock=True):
        self.invoke("init", self.plan)
        plan = json.loads(self.spec.read_bytes())
        plan.update(cohort_reference="PRIVATE-REFERENCE", overlap_review="PRIVATE-REVIEW",
                    minimum_gain=.0125, maximum_interval_width=.125,
                    verified={key: True for key in validation.REVIEW})
        self.spec.write_text(json.dumps(plan), encoding="utf-8")
        if lock:
            self.invoke("lock", self.plan)
        return plan

    def synthetic_inputs(self, labels=None, single_class_sites=False):
        """Reserve the final 40 toy profiles for a separate sealed target."""
        graph, files = fixture("PRAD")
        roster = files["participants.csv"].splitlines()
        hits = files["hits.csv"].splitlines()
        people = {}
        for row in roster[1:121]:
            key, _, site, label = row.split(",")
            people[key] = site, int(label)
        training_hits = {key: set() for key in people}
        target_hits = [hits[0]]
        for row in hits[1:]:
            key, gene = row.split(",")
            if key in people:
                training_hits[key].add(gene)
            else:
                target_hits.append(row)
        target_people = [roster[0]]
        for i, row in enumerate(roster[121:]):
            key, _, _, label = row.split(",")
            if single_class_sites:
                label = str((i // 10) % 2)
            target_people.append(f"{key},PRAD,S{901 + i//10},{label}")
        write_new(self.target, {
            "study.json": definition("PRAD", **(labels or validation.LABELS)),
            "participants.csv": "\n".join(target_people) + "\n",
            "hits.csv": "\n".join(target_hits) + "\n",
        })
        seal(self.target, "PRAD")
        source = Selection(people, training_hits, dict(eligible=len(people)))
        return source, replace(graph, snapshot_sha256="a" * 64)

    @contextmanager
    def training(self, source, graph):
        with patch.dict(os.environ, {"GENE_DOCK_GRAPH": ""}), \
                patch("genedock.series.selection.read_selection", return_value=source) as fetch, \
                patch("genedock.cohort.graph", return_value=graph) as load_graph:
            yield fetch, load_graph

    def prepare_binding(self):
        self.prepare_plan()
        source, graph = self.synthetic_inputs()
        with self.training(source, graph), \
                patch("genedock.studies.validation.evaluate", side_effect=AssertionError):
            self.invoke("bind", self.plan, self.source, self.target)
        return source, graph

    def reject_run(self, target=None):
        with patch("genedock.studies.validation.evaluate", side_effect=AssertionError):
            self.invoke("run", self.plan, self.source, target or self.target, self.result, invalid=True)
        self.assertFalse(self.result.exists())

    def output(self):
        self.assertEqual({p.name for p in self.result.iterdir()}, {"index.html", "private-results.json"})
        if os.name == "posix":
            for path in (self.result, *self.result.iterdir()):
                self.assertEqual(path.stat().st_mode & 0o077, 0)
        html = (self.result / "index.html").read_text(encoding="utf-8")
        self.assertIn("default-src 'none'", html)
        self.assertNotIn("<script", html.lower())
        payload = (self.result / "private-results.json").read_text(encoding="utf-8")
        for forbidden in (str(self.root), "PRIVATE-REFERENCE", "PRIVATE-REVIEW",
                          "P000001", "P000121", "S901", "DEMO0001"):
            self.assertNotIn(forbidden, html + payload)
        return html, json.loads(payload)

    def test_editing_a_template_cannot_change_the_locked_design(self):
        plan = validation.build_plan()
        self.assertIsNot(plan["fixed"]["models"], validation.FIXED["models"])
        self.assertIsNot(plan["fixed"]["target_definition"], validation.LABELS)
        plan["fixed"]["models"].pop()
        plan["fixed"]["target_definition"]["positive"] = "Changed"
        fresh = validation.build_plan()
        self.assertEqual(fresh["fixed"]["target_definition"]["positive"], "8-10")
        self.assertEqual(len(fresh["fixed"]["models"]), 4)

    def test_pending_plan_and_one_time_lock(self):
        self.invoke("init", self.plan)
        self.assertEqual(json.loads(self.spec.read_bytes()), validation.build_plan())
        self.invoke("init", self.plan, invalid=True)
        self.invoke("lock", self.plan, invalid=True)
        self.assertFalse(self.pin.exists())
        self.invoke("run", self.plan, self.source, self.target, self.result, invalid=True)
        self.assertFalse(self.result.exists())

    def test_invalid_criteria_review_and_design_rejected(self):
        plan = self.prepare_plan(lock=False)
        bad_fields = [
            {"minimum_gain": v} for v in (None, True, 0, -.1, 1.01, "0.1", float("nan"))
        ] + [
            {"maximum_interval_width": v} for v in (False, 0, 2.01, float("inf"))
        ] + [
            {"verified": plan["verified"] | {key: False}} for key in validation.REVIEW
        ] + [
            {"cohort_reference": "  "}, {"overlap_review": ""},
            {"fixed": plan["fixed"] | {"models": ["anchor", "genes"]}},
            {"extra": True},
        ]
        for change in bad_fields:
            with self.subTest(change=change):
                self.spec.write_text(json.dumps(plan | change), encoding="utf-8")
                self.invoke("lock", self.plan, invalid=True)
                self.assertFalse(self.pin.exists())
        duplicate = '{"minimum_gain": 1, ' + json.dumps(plan)[1:]
        self.spec.write_text(duplicate, encoding="utf-8")
        self.invoke("lock", self.plan, invalid=True)
        self.assertFalse(self.pin.exists())

    def test_protocol_tamper_stops_before_loading_either_cohort(self):
        plan = self.prepare_plan()
        digest = hashlib.sha256(self.spec.read_bytes()).hexdigest()
        self.assertEqual(self.pin.read_bytes(), (digest + "\n").encode("ascii"))
        self.assertEqual(validation.protocol(self.plan), (plan, digest))
        self.invoke("lock", self.plan, invalid=True)
        self.spec.write_bytes(self.spec.read_bytes() + b" ")
        with patch.object(validation, "load_studies") as loader:
            self.invoke("bind", self.plan, self.source, self.target, invalid=True)
            self.invoke("run", self.plan, self.source, self.target, self.result, invalid=True)
            loader.assert_not_called()
        self.assertFalse(self.result.exists())

    def test_outputs_cannot_overlap_inputs(self):
        self.prepare_plan()
        with patch.object(validation, "load_studies") as loader:
            self.invoke("bind", self.plan, self.source, self.source / "inside", invalid=True)
            for parent in (self.plan, self.source, self.target):
                child = parent / "results"
                self.invoke("run", self.plan, self.source, self.target, child, invalid=True)
                self.assertFalse(child.exists())
            loader.assert_not_called()

    def test_demo_needs_no_external_data_and_never_claims_validation(self):
        with patch.object(validation, "load_studies", side_effect=AssertionError):
            self.invoke("demo", self.result)
            self.invoke("demo", self.result, invalid=True)
        html, payload = self.output()
        self.assertEqual(payload["mode"], "synthetic")
        self.assertIsNone(payload["all_planned_checks_met"])
        self.assertNotIn("protocol_sha256", payload)
        self.assertIn("Synthetic", html)
        self.assertNotIn("All planned checks met", html)
        self.assertEqual(payload["results"]["sample"]["informative_sites"], 4)

    def test_run_uses_locked_thresholds_and_verified_local_inputs(self):
        plan = self.prepare_plan()
        source, graph = self.synthetic_inputs()
        with self.training(source, graph), \
                patch("genedock.studies.validation.evaluate", side_effect=AssertionError):
            self.invoke("bind", self.plan, self.source, self.target)
        with self.training(source, graph) as (fetch, load_graph):
            self.invoke("run", self.plan, self.source, self.target, self.result)
            fetch.assert_called_once_with(self.source, "PRAD")
            load_graph.assert_called_once_with()
        html, payload = self.output()
        self.assertEqual(payload["mode"], "research")
        self.assertEqual(payload["version"], "3.7")
        self.assertEqual(payload["binding_sha256"], hashlib.sha256(self.binding.read_bytes()).hexdigest())
        self.assertEqual(payload["binding_sha256"], self.digest.read_text().strip())
        bound = json.loads(self.binding.read_bytes())
        for key, value in bound.items():
            if key != "schema":
                self.assertEqual(payload[key], value)
        self.assertEqual(len(bound["training_files_sha256"]), 4)
        self.assertTrue(all(k.startswith("TCGA-PRAD.") for k in bound["training_files_sha256"]))
        self.assertNotIn(payload["binding_sha256"], html)
        if os.name == "posix":
            for path in (self.binding, self.digest):
                self.assertEqual(path.stat().st_mode & 0o077, 0)
        self.assertEqual(payload["protocol_sha256"], self.pin.read_text().strip())
        self.assertEqual(payload["graph_sha256"], graph.snapshot_sha256)
        meta = json.loads((self.target / "study.json").read_bytes())
        self.assertEqual(payload["target_sha256"], {k: v for k, v in meta.items() if k.endswith("_sha256")})
        self.assertEqual(payload["definition"], validation.LABELS)
        for key in ("minimum_gain", "maximum_interval_width"):
            self.assertEqual(payload[key], plan[key])
        data = payload["results"]
        self.assertEqual(list(data["models"]), validation.FIXED["models"])
        self.assertEqual(data["sample"]["pairs"], 94)
        self.assertEqual(data["differences"]["primary"]["delta"], -5/94)
        self.assertFalse(payload["all_planned_checks_met"])
        self.assertFalse(payload["checks"]["minimum_gain"])
        self.assertTrue(payload["checks"]["precision"])
        self.assertIn("Private", html)
        self.assertNotIn(payload["protocol_sha256"], html)

    def test_wrong_target_direction_stops_before_source_or_graph(self):
        self.prepare_plan()
        self.synthetic_inputs(validation.LABELS | {"positive": "4-7", "negative": "8-10"})
        with patch("genedock.series.selection.read_selection", side_effect=AssertionError), \
                patch("genedock.cohort.graph", side_effect=AssertionError):
            self.invoke("bind", self.plan, self.source, self.target, invalid=True)
        self.assertFalse(self.binding.exists())
        self.assertFalse(self.result.exists())

    def test_target_tamper_rejected_before_source_loading(self):
        self.prepare_plan()
        self.synthetic_inputs()
        table = self.target / "hits.csv"
        table.write_bytes(table.read_bytes() + b"\n")
        with patch("genedock.series.selection.read_selection", side_effect=AssertionError):
            self.invoke("bind", self.plan, self.source, self.target, invalid=True)
        self.assertFalse(self.binding.exists())
        self.assertFalse(self.result.exists())

    def test_no_pooled_fallback_for_single_class_sites(self):
        self.prepare_plan()
        source, graph = self.synthetic_inputs(single_class_sites=True)
        with self.training(source, graph):
            self.invoke("bind", self.plan, self.source, self.target)
            self.invoke("run", self.plan, self.source, self.target, self.result, invalid=True)
        self.assertFalse(self.result.exists())

    def test_missing_and_repeated_binding_stop_before_loading(self):
        self.prepare_plan()
        source, graph = self.synthetic_inputs()
        with patch.object(validation, "load_studies", side_effect=AssertionError):
            self.reject_run()
        with self.training(source, graph):
            self.invoke("bind", self.plan, self.source, self.target)
        initial = self.binding.read_bytes()
        with patch.object(validation, "load_studies", side_effect=AssertionError):
            self.invoke("bind", self.plan, self.source, self.target, invalid=True)
        self.assertEqual(self.binding.read_bytes(), initial)

    def test_substitute_or_reseal_a_valid_target_before_scoring(self):
        source, graph = self.prepare_binding()
        other = self.root / "other"
        shutil.copytree(self.target, other)
        with self.training(source, graph):
            for table in ("participants.csv", "hits.csv"):
                with self.subTest(table=table):
                    rows = (other / table).read_text().splitlines()
                    if table == "participants.csv":
                        rows[1] = rows[1].replace("S901", "S902")
                    else:
                        rows.pop()
                    (other / table).write_text("\n".join(rows) + "\n")
                    (other / "study.json").write_text(definition("PRAD", **validation.LABELS))
                    seal(other, "PRAD")
                    read_study(other, "PRAD")  # Valid in isolation, wrong bytes for this plan.
                    self.reject_run(other)
                    shutil.copytree(self.target, other, dirs_exist_ok=True)
            with (other / "study.json").open("ab") as f:
                f.write(b" ")
            read_study(other, "PRAD")
            self.reject_run(other)
            shutil.copytree(other, self.target, dirs_exist_ok=True)
            self.reject_run()

    def test_same_inputs_in_a_new_location_still_match(self):
        source, graph = self.prepare_binding()
        other = self.root / "another"
        shutil.copytree(self.target, other)
        with self.training(source, graph):
            self.invoke("run", self.plan, self.source, other, self.result)
        self.output()

    def test_graph_catalogue_or_protocol_substitution_rejected(self):
        source, graph = self.prepare_binding()
        with self.training(source, replace(graph, snapshot_sha256="b" * 64)):
            self.reject_run()
        with self.training(source, graph), patch.object(validation, "sha", return_value="f" * 64):
            self.reject_run()
        catalogue = sources()
        catalogue["TCGA-PRAD.clinical.tsv.gz"]["sha256"] = "d" * 64
        with self.training(source, graph), patch("genedock.series.sources.sources", return_value=catalogue):
            self.reject_run()
        # Recomputing the plan pin in isolation must not update an older binding.
        data = json.loads(self.spec.read_bytes())
        data["minimum_gain"] = .5
        self.spec.write_text(json.dumps(data))
        self.pin.write_text(hashlib.sha256(self.spec.read_bytes()).hexdigest() + "\n")
        with self.training(source, graph):
            self.reject_run()

    def test_binding_bytes_pin_or_links_rejected(self):
        source, graph = self.prepare_binding()
        with self.training(source, graph):
            for path in (self.binding, self.digest):
                raw = path.read_bytes()
                path.write_bytes(raw + b" ")
                self.reject_run()
                path.write_bytes(raw)
                copy = self.root / path.name
                path.rename(copy)
                self.reject_run()
                if os.name == "posix":
                    path.symlink_to(copy)
                    self.reject_run()
                    path.unlink()
                    os.link(copy, path)
                    self.reject_run()
                    path.unlink()
                copy.rename(path)

    @unittest.skipUnless(os.name == "posix", "Uses filesystem links")
    def test_input_links_and_graph_parent_links_rejected(self):
        source, graph = self.prepare_binding()
        link = self.root / "link"
        link.symlink_to(self.target, target_is_directory=True)
        with self.training(source, graph):
            self.reject_run(link)
            with patch.dict(os.environ, {"GENE_DOCK_GRAPH": str(link / "study.json")}):
                self.reject_run()

    def test_v37_demo_uses_exact_method_and_versions_the_rule(self):
        self.invoke("demo", self.result)
        html, payload = self.output()
        self.assertEqual(payload["protocol_version"], "3.7")
        self.assertEqual(payload["decision_rule"], "3.7")
        self.assertEqual(payload["results"]["resampling"]["draws"], 4**4)
        self.assertIn("Exact enumeration", html)
        self.assertIsNone(payload["simulation_warning"])

    def test_legacy_lock_keeps_10000_draws_and_the_original_bytes(self):
        plan = self.prepare_plan(lock=False)
        plan["fixed"] = validation.LEGACY
        self.spec.write_text(json.dumps(plan), encoding="utf-8")
        # A new lock cannot downgrade. Recreate a lock from V3.4 through V3.6.
        self.invoke("lock", self.plan, invalid=True)
        digest = hashlib.sha256(self.spec.read_bytes()).hexdigest()
        self.pin.write_bytes((digest + "\n").encode("ascii"))
        source, graph = self.synthetic_inputs()
        with self.training(source, graph):
            self.invoke("bind", self.plan, self.source, self.target)
            before = {p.name:p.read_bytes() for p in self.plan.iterdir()}
            self.invoke("run", self.plan, self.source, self.target, self.result)
        self.assertEqual(before, {p.name:p.read_bytes() for p in self.plan.iterdir()})
        html, payload = self.output()
        self.assertIn("Legacy plan", html)
        self.assertEqual(payload["protocol_version"], "3.4")
        self.assertEqual(payload["decision_rule"], "3.7")
        self.assertEqual(payload["protocol_sha256"], digest)
        self.assertEqual(payload["results"]["resampling"]["draws"], 10_000)
        self.assertIn("borderline", payload["simulation_warning"])

    def test_excess_decimal_precision_rejected_before_new_lock(self):
        self.prepare_plan(lock=False)
        encoded = self.spec.read_text().replace("0.0125", "0.0125000000000000001")
        self.spec.write_text(encoded, encoding="utf-8")
        self.invoke("lock", self.plan, invalid=True)
        self.assertFalse(self.pin.exists())

    def test_import_ledger_is_bound_and_changes_prevent_loading(self):
        from genedock.studies import maf
        from test_study_maf import CALL, HEADER, PEOPLE, ROSTER
        self.prepare_plan()
        source, graph = self.synthetic_inputs()
        self.target.rename(self.root / "other")
        roster, calls = self.root / "roster.csv", self.root / "fictional.maf"
        roster.write_text((ROSTER + "".join(PEOPLE)).replace("LUAD", "PRAD"), encoding="utf-8")
        calls.write_text(HEADER + CALL, encoding="utf-8")
        maf.convert("PRAD", roster, calls, self.target, include_definition=True)
        spec = self.target / "study.json"
        meta = json.loads(spec.read_bytes()) | validation.LABELS
        spec.write_text(json.dumps(meta), encoding="utf-8")
        seal(self.target, "PRAD")
        with self.training(source, graph):
            self.invoke("bind", self.plan, self.source, self.target)
        ledger = self.target / "import.json"
        expected = hashlib.sha256(ledger.read_bytes()).hexdigest()
        self.assertEqual(json.loads(self.binding.read_bytes())["target_sha256"]["import_sha256"], expected)
        ledger.write_bytes(ledger.read_bytes() + b" ")
        with self.training(source, graph) as (fetch, load_graph):
            self.reject_run()
            fetch.assert_not_called()
            load_graph.assert_not_called()

    def test_gain_and_width_inclusive_zero_checks_strict(self):
        d = dict(delta=.125, fixed=[.0625, .1875], equal=.01, omit=[.01, .2])
        def evaluate(**updates):
            return validation.assess({"differences": {"primary": d | updates}}, .125, .125)
        self.assertTrue(all(evaluate().values()))
        self.assertFalse(evaluate(delta=.124)["minimum_gain"])
        self.assertFalse(evaluate(fixed=[0, .125])["interval_above_zero"])
        self.assertFalse(evaluate(fixed=[.0625, .19])["precision"])
        self.assertFalse(evaluate(equal=0)["equal_site_positive"])
        self.assertFalse(evaluate(omit=[0, .1])["every_omission_positive"])


if __name__ == "__main__":
    unittest.main()
