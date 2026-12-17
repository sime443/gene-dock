"""Exercise the graph runtime with small synthetic matrices and optional local inputs."""

import hashlib
import os
import sqlite3
import unittest
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from scipy import sparse

from genedock.cohort import _clinical, _mixed, graph, require_graph
from genedock.network import Layer, direct, walk


class ComputationTests(unittest.TestCase):
    def test_walk_matches_dense_solution_and_preserves_isolates(self):
        layer = Layer(4, np.array([0, 1]), np.array([1, 2]), np.array([2., 3.]))
        adj = layer.transition()
        self.assertEqual(adj[3, 3], 1.)
        x = sparse.csr_matrix([[1., 0., 1., 0.], [0., 0., 0., 1.]])
        op = sparse.csr_matrix([[.5, 0.], [.5, 0.], [0., .5], [0., .5]])
        result, stats = walk(x, adj, op, batch=1)
        dense = np.linalg.solve(np.eye(4) - .7 * adj.toarray(), .3 * op.toarray())
        np.testing.assert_allclose(result, x @ dense, atol=1e-11, rtol=0.)
        self.assertLess(stats["max_bound"], 1e-8)
        np.testing.assert_array_equal(walk(x, adj, op, restart=1)[0], (x @ op).toarray())

    def test_fallback_is_confined_to_empty_projections(self):
        x = sparse.csr_matrix([[1., 1.], [0., 1.], [0., 1.]])
        scores = direct(x, sparse.csr_matrix([[1.], [0.]]))
        self.assertGreater(scores["genes"][0, 1], 0.)
        np.testing.assert_array_equal(scores["fill"], [[1, 0, 0], [0, 1, 1], [0, 1, 1]])

    def test_held_out_hits_do_not_affect_training_frequencies(self):
        x = sparse.csr_matrix([[1., 1., 0.], [0., 1., 1.], [1., 0., 0.], [1., 0., 0.]])
        site = np.array([0, 0, 1, 1])
        np.testing.assert_array_equal(_mixed(x, site, 10), [True, False, False, False])
        with self.assertRaises(ValueError):
            _mixed(x, np.zeros_like(site), 10)

    def test_reject_duplicate_clinical_keys(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "table.tsv"
            path.write_text("# comment\nID\nexample\nexample\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                _clinical(path, "ID")


class GraphInputTests(unittest.TestCase):
    @patch.dict(os.environ, {}, clear=True)
    def test_require_external_absolute_file(self):
        for value in ("", "relative.sqlite", str(Path(__file__).resolve())):
            os.environ["GENE_DOCK_GRAPH"] = value
            with self.assertRaisesRegex(ValueError, "snapshot"):
                require_graph()

    @patch.dict(os.environ, {}, clear=True)
    def test_reject_symlink_even_with_matching_bytes(self):
        with TemporaryDirectory() as tmp:
            target = Path(tmp).resolve() / "target.sqlite"
            target.write_bytes(b"example")
            link = target.with_name("link.sqlite")
            try:
                link.symlink_to(target)
            except (NotImplementedError, OSError):
                self.skipTest("File symlinks unavailable")
            os.environ["GENE_DOCK_GRAPH"] = str(link)
            os.environ["GENE_DOCK_GRAPH_SHA256"] = hashlib.sha256(target.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "external snapshot"):
                require_graph()

    @patch.dict(os.environ, {}, clear=True)
    def test_verify_bytes_before_sqlite(self):
        with TemporaryDirectory() as tmp, patch("sqlite3.connect") as connect:
            path = Path(tmp).resolve() / "graph.sqlite"
            path.write_bytes(b"invalid")
            os.environ["GENE_DOCK_GRAPH"] = str(path)
            for value in ("", "malformed", "0" * 64):
                os.environ["GENE_DOCK_GRAPH_SHA256"] = value
                with self.assertRaises(ValueError):
                    graph()
            connect.assert_not_called()

    @patch.dict(os.environ, {}, clear=True)
    def test_matching_bytes_do_not_replace_logical_verification(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp).resolve() / "graph.sqlite"
            with closing(sqlite3.connect(path)) as db:
                db.executescript("""
                    CREATE TABLE genes(idx, ensembl_id, hgnc_symbol);
                    CREATE TABLE edges(edge_type, src_idx, dst_idx, weight);
                    CREATE TABLE gene_pathways(pathway_id, gene_idx);
                """)
            os.environ["GENE_DOCK_GRAPH"] = str(path)
            os.environ["GENE_DOCK_GRAPH_SHA256"] = hashlib.sha256(path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "content mismatch"):
                graph()

    @unittest.skipUnless(os.environ.get("GENE_DOCK_GRAPH"), "Optional external graph")
    def test_external_graph(self):
        g = graph()
        self.assertEqual(g.physical.n, g.dependency.n)
        self.assertEqual(g.membership.shape[0], g.physical.n)
        self.assertIn("FOXP1", g.symbols)
        np.testing.assert_allclose(g.membership.sum(axis=0), 1.)
        for layer in (g.physical, g.dependency):
            operator = layer.transition()
            self.assertTrue(np.isfinite(operator.data).all())
            self.assertLess(np.max(np.abs(operator - operator.T)), 1e-12)
