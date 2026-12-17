"""Small, invented reference inputs exercise the build without downloading data."""

import gzip
import hashlib
import json
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

import numpy as np

from genedock import ROOT, builder, cohort
from genedock.builder.identifiers import identifiers
from genedock.builder.weights import correlations


def _id(i):
    return f"ENSG{i:011d}"


def _protein(i):
    return f"9606.ENSP{i:011d}"


def _compressed(path, lines):
    with gzip.open(path, "wt", encoding="utf-8") as stream:
        for line in lines:
            stream.write(line + "\n")


class BuilderTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.target = self.root / "graph.sqlite"
        self.paths = {kind: self.root / name for kind, (name, _) in builder.SOURCES.items()}

        self.aliases = ["#string_protein_id\talias\tsource"]
        for i in (3, 1, 4, 2):
            self.aliases.extend([
                f"{_protein(i)}\t{_id(i)}.1\tEnsembl_gene",
                f"{_protein(i)}\tN{i}\tEnsembl_HGNC_symbol",
                f"{_protein(i)}\t{i}\tEnsembl_HGNC_entrez_id",
            ])
        _compressed(self.paths["aliases"], self.aliases)
        _compressed(self.paths["physical"], [
            "protein1 protein2 combined_score",
            f"{_protein(2)} {_protein(1)} 700",
            f"{_protein(1)} {_protein(2)} 900",
            f"{_protein(2)} {_protein(3)} 699",
            f"{_protein(2)} {_protein(2)} 820",
            f"{_protein(3)} {_protein(4)} 700",
        ])
        self.paths["reactome"].write_text(
            f"{_id(1)}.2\tR-HSA-1\t-\tTest\t-\tHomo sapiens\n" * 2
            + f"{_id(2)}\tR-HSA-1\t-\tTest\t-\tOther\n", encoding="utf-8")
        self.paths["depmap"].write_text(
            "ModelID,N1 (1),N2 (2),N3 (3),N4 (4)\n"
            "a,1,3,1,2\nb,1,3,1,2\nc,,2,2,2\nd,3,1,,2\ne,3,1,,2\n",
            encoding="utf-8")
        self.sources = {kind: (path.name, hashlib.sha256(path.read_bytes()).hexdigest())
                        for kind, path in self.paths.items()}

    def test_sqlite_projection(self):
        # Column 1 passes at 80% coverage. Columns 3 and 4 fail coverage and variance.
        expected = {
            "genes": [(i - 1, _id(i), f"N{i}") for i in range(1, 5)],
            "edges": [("CO_ESSENTIAL", 0, 1, 1.0),
                      ("PHYSICALLY_BINDS", 0, 1, 0.9), ("PHYSICALLY_BINDS", 2, 3, 0.7)],
            "gene_pathways": [("R-HSA-1", 0)],
        }
        encoded = "".join(json.dumps([name, rows], separators=(",", ":")) + "\n"
                          for name, rows in expected.items())
        digest = hashlib.sha256(encoded.encode("ascii")).hexdigest()
        with patch.object(builder, "SOURCES", self.sources), \
                patch.object(cohort, "GRAPH_CONTENT_SHA256", digest):
            actual = builder.build(self.root, self.target)
        self.assertEqual(actual, hashlib.sha256(self.target.read_bytes()).hexdigest())
        with closing(sqlite3.connect(self.target)) as db:
            tables = db.execute("SELECT name FROM sqlite_master WHERE type='table'")
            self.assertEqual({name for name, in tables}, set(expected))
            for name, sql in cohort.GRAPH_QUERIES:
                self.assertEqual(db.execute(sql).fetchall(), expected[name])
            with self.assertRaises(sqlite3.IntegrityError):
                db.execute("INSERT INTO edges VALUES ('CO_ESSENTIAL', 2, 1, 0.5)")

    def test_rejects_wrong_source_or_graph_before_writing(self):
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            builder.build(self.root, self.target)
        with patch.object(builder, "SOURCES", self.sources):
            with self.assertRaisesRegex(ValueError, "graph content"):
                builder.build(self.root, self.target)
        self.assertFalse(self.target.exists())

    def test_external_new_file_only(self):
        with self.assertRaisesRegex(ValueError, "outside"):
            builder.build(self.root, ROOT / "graph.sqlite")
        self.target.write_bytes(b"keep")
        with self.assertRaisesRegex(ValueError, "new destination"):
            builder.build(self.root, self.target)
        self.assertEqual(self.target.read_bytes(), b"keep")

    def test_ambiguous_names_never_use_lower_tiers(self):
        _compressed(self.paths["aliases"], self.aliases + [
            f"{_protein(2)}\tN1\tEnsembl_HGNC_symbol",
            f"{_protein(1)}\tSPARE\tUniProt_GN_Name",
            f"{_protein(3)}\t{_id(4)}\tEnsembl_gene",
        ])
        ids = identifiers(self.paths["aliases"])
        self.assertIsNone(ids.symbols[_id(1)])
        self.assertIsNone(ids.symbols[_id(2)])
        self.assertNotIn(_id(3), ids.symbols)

    def test_ties_use_id_order_and_union(self):
        genes = [_id(i) for i in reversed(range(27))]
        x = np.tile([[-1], [-1], [1], [1]], (1, len(genes)))
        pairs = correlations(genes, x)
        self.assertEqual(len(pairs), 27 * 26 // 2 - 1)
        self.assertNotIn((_id(25), _id(26)), pairs)
