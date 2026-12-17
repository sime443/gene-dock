"""Private provenance and public output boundaries using only a fictional study."""

from dataclasses import replace
import hashlib
import json
import os
from pathlib import Path
import stat
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from genedock import sha
from genedock.studies import inputs, receipt
from genedock.studies.analysis import evaluate, prepare
from genedock.studies.reports import render
from genedock.studies.synthetic import fixture
from genedock.studies.workspace import write_new


class ReceiptTests(unittest.TestCase):
    def setUp(self):
        root = TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.root = Path(root.name).resolve()
        self.out = self.root / "output"
        self.study, self.meta = self.study_for("A")
        self.files = render(evaluate(self.study, "PRAD", mode="research"))

    def study_for(self, tag):
        folder = self.root / tag
        network, files = fixture("PRAD")
        spec = json.loads(files["study.json"])
        spec.update(endpoint=f"Fictional question {tag} <private>",
                    positive=f"First class {tag}", negative=f"Second class {tag}")
        files["study.json"] = json.dumps(spec)
        # Deliberately keep a zero-hit row in an extra site for the eligible counts.
        files["participants.csv"] += "P000161,PRAD,S006,0\n"
        write_new(folder, files)
        inputs.seal(folder, "PRAD")
        with patch.object(inputs, "_read", wraps=inputs._read) as read:
            people, hits, meta = inputs.read_study(folder, "PRAD")
            self.assertEqual(read.call_count, 3)
        self.assertEqual((people, hits), inputs.read_inputs(folder, "PRAD"))
        self.assertEqual(meta, json.loads((folder / "study.json").read_bytes()))
        return prepare(people, hits, network), meta

    def publish(self, method="fixed", **kwargs):
        return receipt.publish(self.out, self.files, self.meta, self.study, method, **kwargs)

    def test_private_receipt_and_sealed_input_snapshot(self):
        # Editing input files after the verified read must not change the receipt.
        (self.root / "A" / "study.json").write_text("{}")
        self.study.g = replace(self.study.g, snapshot_sha256="a"*64,
                               verified_content_sha256="b"*64)
        token = self.publish()
        self.assertRegex(token, r"^GD-[A-F0-9]{20}$")
        self.assertEqual({p.name for p in self.out.iterdir()}, {"share", "private"})
        private = self.out / "private"
        self.assertEqual({p.name for p in private.iterdir()}, {"receipt.json", "index.html"})
        record = json.loads((private / "receipt.json").read_bytes())
        self.assertEqual(record["run_code"], token)
        self.assertEqual((record["method"], record["version"]), ("fixed", "3.7"))
        self.assertEqual(record["graph"], {"snapshot_sha256": "a"*64, "verified_content_sha256": "b"*64})
        counts = record["counts"]
        self.assertEqual((counts["eligible"], counts["mapped"]), (161, 160))
        self.assertEqual((counts["eligible_sites"], counts["mapped_sites"]), (6, 5))
        self.assertEqual(counts["informative_sites"], 5)
        self.assertEqual(record["outcomes"]["eligible"], {"negative": 81, "positive": 80})
        for key, values in record["outcomes"].items():
            self.assertEqual(sum(values.values()), counts[key])
        self.assertEqual(counts["mixed"], int(self.study.mixed[10].sum()))
        self.assertEqual(counts["paired_people"], counts["mixed"])
        pairs = 0
        for site in self.study.sites:
            y = self.study.y[(self.study.s == site) & self.study.mixed[10]]
            pairs += int((y == 1).sum()) * int((y == 0).sum())
        self.assertEqual(counts["pairs"], pairs)
        share = self.out / "share"
        self.assertEqual((share / "run-code.txt").read_text(), token + "\n")
        self.assertIn(token, (share / "index.html").read_text(encoding="utf-8"))
        self.assertNotIn(token, self.files["index.html"])
        self.assertEqual(record["share_sha256"], {p.name: sha(p) for p in share.iterdir()})
        combined = "".join(p.read_text(encoding="utf-8") for p in share.iterdir())
        for name, value in self.meta.items():
            if name in ("schema", "project"):
                continue
            self.assertEqual(record[name], value)
            self.assertNotIn(value, combined)
        for value in ("a"*64, "b"*64, "paired_people", "informative_sites"):
            self.assertNotIn(value, combined)
        self.assertNotRegex(combined + json.dumps(record), r"\bP\d{6}\b|\bS\d{3}\b|DEMO\d{4}")
        self.assertNotIn(str(self.root), combined + json.dumps(record))
        if os.name == "posix":
            for item in (self.out, *self.out.rglob("*")):
                self.assertEqual(stat.S_IMODE(item.stat().st_mode) & 0o077, 0)

    def test_different_endpoints_and_reruns_have_unrelated_codes(self):
        other, metadata = self.study_for("B")
        self.assertEqual(render(evaluate(other, "PRAD", mode="research")), self.files)
        codes = []
        records = []
        for i, (study, meta) in enumerate([(self.study, self.meta), (other, metadata),
                                           (self.study, self.meta)]):
            path = self.root / str(i)
            codes.append(receipt.publish(path, self.files, meta, study, "fixed"))
            records.append(json.loads((path / "private" / "receipt.json").read_bytes()))
        self.assertEqual(len(set(codes)), 3)
        self.assertNotEqual(records[0]["definition_sha256"], records[1]["definition_sha256"])
        self.assertEqual(records[0]["definition_sha256"], records[2]["definition_sha256"])
        self.assertTrue(all(v is None for v in records[0]["graph"].values()))

    def test_adaptive_private_metrics_bound_to_receipt(self):
        from genedock.studies import adaptive, adaptive_report
        summary = adaptive.evaluate(self.study, "PRAD")
        value = json.dumps(summary) + "\n"
        # Reject results and private metrics produced by different methods.
        self.assertRaises(ValueError, self.publish, "adaptive", private_files={"metrics.json": value})
        self.files = adaptive_report.render(summary)
        self.publish("adaptive", private_files={"metrics.json": value})
        private = self.out / "private"
        self.assertEqual((private / "metrics.json").read_text(), value)
        receipt_data = json.loads((private / "receipt.json").read_bytes())
        self.assertEqual(receipt_data["private_sha256"],
                         {"metrics.json": hashlib.sha256(value.encode()).hexdigest(),
                          "index.html": sha(private / "index.html")})
        self.assertEqual(receipt_data["method"], "adaptive")
        for item in (self.out / "share").iterdir():
            self.assertNotIn("supported_pairs", item.read_text(encoding="utf-8"))

    def test_publish_fails_before_writing_invalid_inputs(self):
        self.assertRaises(ValueError, self.publish, "unknown")
        self.assertRaises(ValueError, self.publish, "fixed", private_files={"metrics.json": '{"ok":1}'})
        for name in ("../x", "report.html", "receipt.json", "RUN-CODE.TXT", ".", "sub/file"):
            with patch.dict(self.files, {name: "value"}):
                self.assertRaises(ValueError, self.publish)
            self.assertRaises(ValueError, self.publish, "adaptive", private_files={name: '{"ok":1}'})
        for text in ('{"v":NaN}', '{"v":-Infinity}', '{"v":1e500}', '[1,2]',
                     '{"k":0,"k":1}', 1, object(), {"v": 2}):
            self.assertRaises(ValueError, self.publish, "adaptive", private_files={"metrics.json": text})
        for change in ({"project": "OV"}, {"endpoint": "changed"}, {"hits_sha256": ""}):
            with patch.dict(self.meta, change):
                self.assertRaises(ValueError, self.publish)
        self.assertFalse(self.out.exists())

    def test_exclusive_creation_link_checks_and_rollback(self):
        original = receipt._owner_only
        def fail(path, flags):
            if Path(path).name == "models.csv":
                raise OSError("simulated")
            return original(path, flags)

        with patch.object(receipt, "_owner_only", side_effect=fail):
            self.assertRaises(OSError, self.publish)
        self.assertFalse(self.out.exists())
        self.publish()
        old = sha(self.out / "private" / "receipt.json")
        self.assertRaises(ValueError, self.publish)
        self.assertEqual(sha(self.out / "private" / "receipt.json"), old)
        link = self.root / "link"
        try:
            link.symlink_to(self.out, target_is_directory=True)
        except (OSError, NotImplementedError):
            self.skipTest("Symlinks unavailable")
        self.out = link / "another"
        self.assertRaises(ValueError, self.publish)
        self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()
