"""Offline reference graph build. All four original inputs are required."""

import hashlib
import sqlite3
from contextlib import closing
from pathlib import Path

from .. import ROOT, check, destination, sha
from ..cohort import verify_graph
from .identifiers import identifiers, memberships, physical
from .weights import correlations, read_matrix
from ..reference_files import SOURCES

SCHEMA = """
PRAGMA foreign_keys = ON;
CREATE TABLE genes(
    idx INTEGER PRIMARY KEY,
    ensembl_id TEXT NOT NULL UNIQUE,
    hgnc_symbol TEXT UNIQUE
);
CREATE TABLE edges(
    edge_type TEXT NOT NULL CHECK(edge_type IN ('PHYSICALLY_BINDS', 'CO_ESSENTIAL')),
    src_idx INTEGER NOT NULL REFERENCES genes(idx),
    dst_idx INTEGER NOT NULL REFERENCES genes(idx),
    weight REAL NOT NULL CHECK(weight > 0 AND weight <= 1),
    CHECK(src_idx < dst_idx),
    PRIMARY KEY(edge_type, src_idx, dst_idx)
) WITHOUT ROWID;
CREATE TABLE gene_pathways(
    pathway_id TEXT NOT NULL,
    gene_idx INTEGER NOT NULL REFERENCES genes(idx),
    PRIMARY KEY(pathway_id, gene_idx)
) WITHOUT ROWID;
"""


def _inputs(directory):
    check(directory.is_dir() and not directory.is_symlink()
          and not directory.resolve().is_relative_to(ROOT),
          "Choose a source directory outside this repository")
    paths = {}
    for kind, (name, expected) in SOURCES.items():
        path = directory / name
        check(path.is_file() and not path.is_symlink(), f"Missing or linked input {name}")
        check(sha(path) == expected, f"SHA-256 mismatch for {name}")
        paths[kind] = path
    return paths


def _populate(db, paths):
    db.executescript(SCHEMA)
    ids = identifiers(paths["aliases"])
    index = {g: i for i, g in enumerate(sorted(ids.symbols))}
    db.executemany("INSERT INTO genes VALUES (?, ?, ?)",
                   ((i, g, ids.symbols[g]) for g, i in index.items()))
    db.executemany("INSERT INTO gene_pathways VALUES (?, ?)",
                   memberships(paths["reactome"], index))

    def add_edges(kind, pairs):
        db.executemany("INSERT INTO edges VALUES (?, ?, ?, ?)",
                       ((kind, index[a], index[b], abs(score))
                        for (a, b), score in sorted(pairs.items())))

    add_edges("PHYSICALLY_BINDS", physical(paths["physical"], ids.proteins))
    add_edges("CO_ESSENTIAL", correlations(*read_matrix(paths["depmap"], ids)))


def build(source, output):
    """Return the new file's SHA-256 only after validating the complete graph."""
    target = destination(output)
    check(target.parent.is_dir(), "Choose an existing output directory")
    paths = _inputs(Path(source))
    with closing(sqlite3.connect(":memory:")) as db:
        with db:
            _populate(db, paths)
        check(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)]
              and not db.execute("PRAGMA foreign_key_check").fetchone(),
              "Graph database integrity check failed")
        verify_graph(db)
        content = db.serialize()
    with target.open("xb") as stream:
        stream.write(content)
    return hashlib.sha256(content).hexdigest()
