"""Fabricated samples and labels exercise the offline MAF import."""

import gzip
import hashlib
import io
import json
import os
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from genedock import ROOT
from genedock.studies import inputs, maf


def barcode(site, person, sample="01"):
    return "-".join(("TCGA", site, person, sample))


FIRST = barcode("ZX", "AAAA", "01A-01D-ZZZZ-01")
SECOND = barcode("ZX", "BBBB", "01B")
THIRD = barcode("ZY", "CCCC")
FOURTH = barcode("ZZ", "DDDD")
ROSTER = "sample_id,project,site,label\n"
PEOPLE = [f"{THIRD},LUAD,ZY,1\n", f"{SECOND},LUAD,ZX,0\n",
          f"{FOURTH},LUAD,ZZ,0\n", f"{FIRST},LUAD,ZX,1\n"]
HEADER = "Hugo_Symbol\tTumor_Sample_Barcode\tVariant_Classification\n"
CALL = f"Alpha\t{FIRST}\tMissense_Mutation\n"


class MafImportTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.roster = self.root / "roster.csv"
        self.calls = self.root / "private.maf"
        self.target = self.root / "new"
        self.roster.write_text(ROSTER + "".join(PEOPLE), encoding="utf-8")
        self.calls.write_text(HEADER + CALL, encoding="utf-8")

    def reject(self, code="LUAD"):
        with self.assertRaises(ValueError) as caught:
            maf.convert(code, self.roster, self.calls, self.target)
        for secret in (FIRST, SECOND, "PRIVATE", str(self.root), self.calls.name):
            self.assertNotIn(secret, str(caught.exception))
        self.assertFalse(self.target.exists())

    def test_reproducible_private_tables_and_downstream_sealing(self):
        records = [CALL, CALL, f"Alpha\t{FIRST}\tNonsense_Mutation\n",
                   f"Zeta-2.1\t{FIRST}\tIn_Frame_Ins\n", f"Alpha\t{THIRD}\tSplice_Site\n",
                   f"Beta\t{SECOND}\tSilent\n", f"Unknown\t{SECOND}\tMissense_Mutation\n"]
        expected = {
            "participants.csv": (b"person_id,project,site,label\nP000001,LUAD,S001,1\n"
                                 b"P000002,LUAD,S001,0\nP000003,LUAD,S002,1\nP000004,LUAD,S003,0\n"),
            "hits.csv": b"person_id,gene\nP000001,Alpha\nP000001,Zeta-2.1\nP000003,Alpha\n",
        }
        output = io.StringIO()
        with patch("socket.socket", side_effect=AssertionError), \
                redirect_stdout(output), redirect_stderr(output):
            self.calls.write_text(HEADER + "".join(records), encoding="utf-8")
            maf.convert("LUAD", self.roster, self.calls, self.target)
            self.roster.write_text(ROSTER + "".join(reversed(PEOPLE)), encoding="utf-8")
            compressed = self.root / "cohort.maf.gz"
            extra = "Mutation_Status\tOther\t" + HEADER
            extra += "".join("Somatic\tPRIVATE\t" + r for r in reversed(records))
            body = "\ufeff#version 2.4\n# metadata\n" + extra
            compressed.write_bytes(gzip.compress(body.replace("\n", "\r\n").encode("utf-8")))
            maf.convert("LUAD", self.roster, compressed, self.root / "repeat")
        self.assertEqual(output.getvalue(), "")
        for folder in (self.target, self.root / "repeat"):
            self.assertEqual({p.name: p.read_bytes() for p in folder.iterdir()}, expected)

        manifest = dict(schema=1, project="LUAD", endpoint="Synthetic outcome", positive="Yes",
                        negative="No", participants_sha256="", hits_sha256="", definition_sha256="")
        (self.target / "study.json").write_text(json.dumps(manifest), encoding="utf-8")
        inputs.seal(self.target, "LUAD")
        people, genes = inputs.read_inputs(self.target, "LUAD")
        self.assertEqual(len(people), 4)
        self.assertEqual(genes["P000002"], set())
        self.assertEqual(genes["P000004"], set())

    def test_exact_qualifying_classes(self):
        keep = ("Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Splice_Site",
                "Translation_Start_Site", "Frame_Shift_Ins", "Frame_Shift_Del", "In_Frame_Ins",
                "In_Frame_Del")
        drop = ("Silent", "Intron", "IGR", "Splice_Region", "5'UTR", "3'UTR", "RNA")
        lines = [f"G{i}\t{FIRST}\t{kind}\n" for i, kind in enumerate(keep + drop)]
        self.calls.write_text(HEADER + "".join(lines), encoding="utf-8")
        maf.convert("LUAD", self.roster, self.calls, self.target)
        expected = ["person_id,gene"] + [f"P000001,G{i}" for i in range(len(keep))]
        self.assertEqual((self.target / "hits.csv").read_text().splitlines(), expected)

    def test_blood_tumors_and_zero_qualifying_genes(self):
        ids = [barcode("ZY", f"{i:04d}", kind) for i, kind in enumerate(("03", "09", "40"))]
        roster = ROSTER + "".join(f"{s},LAML,ZY,{i % 2}\n" for i, s in enumerate(ids))
        self.roster.write_text(roster, encoding="utf-8")
        rows = [f"{g}\t{ids[0]}\tMissense_Mutation\n" for g in ("UNKNOWN", ".", "N/A", "NA", "0")]
        self.calls.write_text(HEADER + "".join(rows), encoding="utf-8")
        maf.convert("LAML", self.roster, self.calls, self.target)
        self.assertEqual((self.target / "hits.csv").read_bytes(), b"person_id,gene\n")
        self.assertEqual(len((self.target / "participants.csv").read_bytes().splitlines()), 4)

    def test_reject_bad_roster_and_duplicate_participant(self):
        data = ROSTER + "".join(PEOPLE)
        self.reject("PRIVATE")
        for bad in (ROSTER, data.replace("site,label", "label,site"), data + PEOPLE[1],
                    data + f"{SECOND[:15]}C,LUAD,ZX,1\n", data.replace(",ZX,", ",XX,"),
                    data.replace("LUAD", "TCGA-LUAD"), data.replace(",1\n", ",01\n"),
                    data.replace(SECOND, SECOND[:12]), data.replace(FIRST, FIRST[:-1]),
                    data.replace(THIRD, THIRD.lower()), data + "\n", data + '"PRIVATE'):
            self.roster.write_text(bad, encoding="utf-8")
            self.reject()
        for kind in ("00", "10", "11", "12", "13", "14", "20", "50"):
            bad = data.replace(SECOND, barcode("ZX", "BBBB", kind))
            self.roster.write_text(bad, encoding="utf-8")
            self.reject()

    def test_malformed_maf_or_sample_outside_roster(self):
        wrong = f"Unknown\t{FIRST[:15]}\tSilent\n"
        for bad in ("", HEADER, HEADER.replace("Hugo_Symbol", "symbol") + CALL,
                    "Hugo_Symbol\t" + HEADER + "Alpha\t" + CALL,
                    HEADER + CALL + wrong, HEADER + CALL + CALL.replace(FIRST, FIRST[:-1]),
                    HEADER + CALL + "PRIVATE\n", HEADER + CALL + "\n",
                    HEADER + CALL.replace("Missense_Mutation", "Missense_Mutatio"),
                    "Mutation_Status\t" + HEADER + "Germline\t" + CALL):
            self.calls.write_text(bad, encoding="utf-8")
            self.reject()
        for gene in ("", "=PRIVATE", "PRIVATE VALUE", "G" * 65, FIRST, FIRST[:12]):
            self.calls.write_text(HEADER + CALL.replace("Alpha", gene), encoding="utf-8")
            self.reject()
        self.calls.write_bytes(b"\xffPRIVATE")
        self.reject()
        self.calls = self.root / "private.maf.gz"
        self.calls.write_bytes(gzip.compress((HEADER + CALL).encode())[:-5])
        self.reject()

    def test_external_inputs_and_new_destination_only(self):
        with patch.object(maf, "ROOT", self.root):
            self.reject()
        self.target = ROOT / "private-output"
        self.reject()
        self.target = self.root
        with self.assertRaises(ValueError):
            maf.convert("LUAD", self.roster, self.calls, self.target)
        self.assertEqual(self.calls.read_text(), HEADER + CALL)

    def test_links_rejected(self):
        actual = self.calls.rename(self.root / "PRIVATE")
        try:
            self.calls.hardlink_to(actual)
            self.reject()
            self.calls.unlink()
            self.calls.symlink_to(actual)
            self.reject()
            self.calls.unlink()
            actual.rename(self.calls)
            parent = self.root / "parent"
            parent.symlink_to(self.root, target_is_directory=True)
        except (OSError, NotImplementedError):
            self.skipTest("Cannot create links")
        self.target = parent / "new"
        self.reject()
        self.target = self.root / "new"
        self.roster = parent / self.roster.name
        self.reject()

    def test_failed_output_leaves_no_partial_tables(self):
        real_open = os.open

        def fail_second(path, *args, **kwargs):
            if Path(path).name == "hits.csv":
                raise OSError("PRIVATE")
            return real_open(path, *args, **kwargs)

        with patch.object(maf.os, "open", side_effect=fail_second):
            self.reject()

    def test_failure_on_last_file_allows_retry(self):
        real_open = os.open

        def fail_last(path, *args, **kwargs):
            if Path(path).name == "study.json":
                raise OSError("disk full")
            return real_open(path, *args, **kwargs)

        with patch.object(maf.os, "open", side_effect=fail_last):
            with self.assertRaises(ValueError):
                maf.convert("LUAD", self.roster, self.calls, self.target, include_definition=True)
        self.assertFalse(self.target.exists())
        maf.convert("LUAD", self.roster, self.calls, self.target, include_definition=True)
        self.assertEqual({item.name for item in self.target.iterdir()},
                         {"participants.csv", "hits.csv", "study.json", "import.json"})

    def template(self, name="new", calls=None):
        folder = self.root / name
        maf.convert("LUAD", self.roster, calls or self.calls, folder, include_definition=True)
        path = folder / "study.json"
        data = json.loads(path.read_bytes())
        data.update(endpoint="Synthetic outcome", positive="Yes", negative="No")
        path.write_text(json.dumps(data), encoding="utf-8")
        return folder

    def test_identical_tables_preserve_distinct_histories_after_sealing(self):
        absent = self.template("absent")
        self.calls.write_text(HEADER + CALL + f"Alpha\t{SECOND}\tSilent\n"
                              f"Unknown\t{THIRD}\tMissense_Mutation\n", encoding="utf-8")
        filtered = self.template("filtered")
        for path in (absent, filtered):
            inputs.seal(path, "LUAD")
        a, b = (inputs.read_study(path, "LUAD") for path in (absent, filtered))
        self.assertEqual(a[:2], b[:2])
        for key in ("participants_sha256", "hits_sha256"):
            self.assertEqual(a[2][key], b[2][key])
        for key in ("import_sha256", "definition_sha256"):
            self.assertNotEqual(a[2][key], b[2][key])
        self.assertEqual(a[2]["import_counts"], dict(no_row=3, filtered_only=0,
                                                     missing_symbol=0, retained=1))
        self.assertEqual(b[2]["import_counts"], dict(no_row=1, filtered_only=1,
                                                     missing_symbol=1, retained=1))
        raw = (filtered / "import.json").read_bytes()
        ledger = json.loads(raw)
        self.assertEqual(ledger["coverage"], "unknown")
        self.assertEqual(ledger["by_outcome"]["positive"]["missing_symbol"], 1)
        self.assertEqual(ledger["by_outcome"]["negative"]["filtered_only"], 1)
        self.assertEqual(ledger["records"]["P000004"]["state"], "no_row")
        self.assertEqual(hashlib.sha256(raw).hexdigest(), b[2]["import_sha256"])
        (absent / "import.json").write_bytes(raw)
        with self.assertRaisesRegex(ValueError, "import.json"):
            inputs.read_study(absent, "LUAD")

    def test_exact_import_bytes_and_accounting_are_private(self):
        compressed = self.root / "sensitive.maf.gz"
        rows = (HEADER + CALL * 2 + f"Alpha\t{FIRST}\tSilent\n"
                f"NA\t{FIRST}\tSplice_Site\n" + f"Beta\t{SECOND}\tSilent\n"
                f"Unknown\t{SECOND}\tMissense_Mutation\n")
        body = "\ufeff# sensitive annotation\n" + rows
        compressed.write_bytes(gzip.compress(body.replace("\n","\r\n").encode("utf-8")))
        folder = self.template(calls=compressed)
        inputs.seal(folder, "LUAD")
        _, _, meta = inputs.read_study(folder, "LUAD")
        raw = (folder / "import.json").read_text(encoding="ascii")
        for token in ("TCGA-", "sensitive", "Alpha", "Beta", str(self.root), self.roster.name):
            self.assertNotIn(token, raw)
        ledger = json.loads(raw)
        for key, path in (("roster", self.roster), ("maf", compressed),
                          ("participants", folder / "participants.csv"), ("hits", folder / "hits.csv")):
            self.assertEqual(ledger[key + "_sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
        self.assertEqual(ledger["rows"], dict(filtered_rows=2, missing_symbol_rows=2, retained_rows=2))
        self.assertEqual(ledger["records"]["P000001"]["distinct_hits"], 1)
        self.assertEqual(ledger["records"]["P000001"]["state"], "retained")
        self.assertEqual(ledger["records"]["P000002"]["state"], "missing_symbol")
        self.assertEqual(meta["import_counts"], ledger["counts"])
        if os.name == "posix":
            for path in folder.iterdir():
                self.assertFalse(path.stat().st_mode & 0o077)

    def test_ledger_required_before_and_after_sealing(self):
        folder = self.template()
        ledger = folder / "import.json"
        original = ledger.read_bytes()
        for operation in (inputs.seal, inputs.read_study):
            ledger.unlink()
            with self.assertRaisesRegex(ValueError, "import.json"):
                operation(folder, "LUAD")
            ledger.write_bytes(original + b" ")
            with self.assertRaisesRegex(ValueError, "import.json"):
                operation(folder, "LUAD")
            ledger.write_bytes(original)
            operation(folder, "LUAD")

    def test_import_binds_tables_before_seal(self):
        folder = self.template()
        hits = folder / "hits.csv"
        hits.write_bytes(hits.read_bytes().replace(b"Alpha", b"Beta"))
        with self.assertRaisesRegex(ValueError, "import.json"):
            inputs.seal(folder, "LUAD")
        self.assertEqual(json.loads((folder / "study.json").read_bytes())["hits_sha256"], "")

    def test_altered_history_rejected_even_after_rehash(self):
        folder = self.template()
        ledger = folder / "import.json"
        original = ledger.read_bytes()
        manifest = folder / "study.json"
        meta = json.loads(manifest.read_bytes())
        for field, value in (("retained_rows", 0), ("retained_rows", True),
                             ("missing_symbol_rows", -1), ("state", "PRIVATE"),
                             ("filtered_rows", 1), ("distinct_hits", 42)):
            f = json.loads(original)
            f["records"]["P000001"][field] = value
            ledger.write_bytes((json.dumps(f, indent=2) + "\n").encode("ascii"))
            meta["import_sha256"] = hashlib.sha256(ledger.read_bytes()).hexdigest()
            manifest.write_text(json.dumps(meta), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "import.json") as exc:
                inputs.seal(folder, "LUAD")
            self.assertNotIn("PRIVATE", str(exc.exception))

    def test_schema_and_summary_cannot_be_silently_downgraded(self):
        folder = self.template()
        inputs.seal(folder, "LUAD")
        path = folder / "study.json"
        original = json.loads(path.read_bytes())
        for value in (0, True, -1, 2000000):
            altered = dict(original["import_counts"], no_row=value)
            path.write_text(json.dumps(original | {"import_counts": altered}), encoding="utf-8")
            with self.assertRaises(ValueError):
                inputs.read_study(folder, "LUAD")
        (folder / "import.json").unlink()
        older = {k:v for k,v in original.items() if not k.startswith("import_")}
        older["schema"] = 1
        path.write_text(json.dumps(older), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "checksum"):
            inputs.read_study(folder, "LUAD")

    def test_ledger_write_failure_rolls_back_entire_import(self):
        real_open = os.open
        def fail(path, *args, **kwargs):
            if Path(path).name == "import.json":
                raise OSError("PRIVATE")
            return real_open(path, *args, **kwargs)
        with patch.object(maf.os, "open", side_effect=fail):
            with self.assertRaises(ValueError) as exc:
                self.template()
            self.assertNotIn("PRIVATE", str(exc.exception))
        self.assertFalse(self.target.exists())

    def test_bad_line_reports_location_without_echoing_values(self):
        self.calls.write_text("# ignored\n" + HEADER + CALL + f"PRIVATE VALUE\t{THIRD}\tSplice_Site\n",
                              encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "MAF line 4") as exc:
            self.template()
        for value in ("PRIVATE", THIRD, str(self.root)):
            self.assertNotIn(value, str(exc.exception))
        self.assertFalse(self.target.exists())
