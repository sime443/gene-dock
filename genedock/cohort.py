"""Load the benchmark inputs for local computation without exporting source rows."""

import csv
import gzip
import hashlib
import json
import os
import re
import sqlite3
from collections import Counter, defaultdict
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import sparse

from . import FILES, ROOT, check, input_guard
from .network import Layer

# The logical digest covers the ordered graph columns consumed by the benchmark.
# Rebuilding SQLite with a different page layout leaves this check unchanged.
GRAPH_CONTENT_SHA256 = "b46251b58ccc4f8cf9c8bed22386bcf24cc60a93b0f4ad0093596bac620cba26"
GRAPH_QUERIES = (
    ("genes", "SELECT idx, ensembl_id, hgnc_symbol FROM genes ORDER BY idx"),
    ("edges", "SELECT edge_type, src_idx, dst_idx, weight FROM edges "
              "ORDER BY edge_type, src_idx, dst_idx"),
    ("gene_pathways", "SELECT pathway_id, gene_idx FROM gene_pathways "
                      "ORDER BY pathway_id, gene_idx"),
)
CODING = frozenset({
    "missense_variant", "frameshift_variant", "start_lost", "stop_gained", "stop_lost",
    "inframe_insertion", "inframe_deletion", "splice_donor_variant", "splice_acceptor_variant",
})
LABELS = {"Negative": 1, "Positive": 0}


def verify_graph(db):
    """Check the graph's logical content independently of the container file."""
    digest = hashlib.sha256()
    for name, sql in GRAPH_QUERIES:
        rows = db.execute(sql).fetchall()
        encoded = json.dumps([name, rows], ensure_ascii=True, separators=(",", ":"),
                             allow_nan=False)
        digest.update(encoded.encode("ascii"))
        digest.update(b"\n")
    check(digest.hexdigest() == GRAPH_CONTENT_SHA256, "Reference graph content mismatch")


def require_graph():
    """Return the exact snapshot bytes verified against a separately supplied digest."""
    value = os.environ.get("GENE_DOCK_GRAPH")
    check(value, "Set GENE_DOCK_GRAPH to the external SQLite snapshot")
    path = Path(value)
    check(path.is_absolute() and not path.is_symlink() and path.is_file()
          and not path.resolve().is_relative_to(ROOT), "Use an external snapshot file")
    expected = os.environ.get("GENE_DOCK_GRAPH_SHA256", "").strip().lower()
    check(re.fullmatch(r"[0-9a-f]{64}", expected), "Set a trusted GENE_DOCK_GRAPH_SHA256")
    content = path.read_bytes()
    check(hashlib.sha256(content).hexdigest() == expected, "Snapshot file digest mismatch")
    return content


@dataclass(frozen=True)
class Graph:
    physical: Layer
    dependency: Layer
    symbols: dict
    membership: sparse.csr_matrix
    verified_content_sha256: str | None = None
    snapshot_sha256: str | None = None


def _layer(db, n, name):
    rows = db.execute("SELECT src_idx, dst_idx, weight FROM edges WHERE edge_type=? "
                      "ORDER BY src_idx, dst_idx", (name,))
    a, b, w = map(np.asarray, zip(*rows, strict=True))
    return Layer(n, a, b, w)


def _memberships(pairs, n):
    sizes = Counter(key for key, _ in pairs)
    columns = {key: i for i, key in enumerate(sorted(
        key for key, size in sizes.items() if 5 <= size <= 250
    ))}
    rows, cols = map(np.asarray, zip(*((idx, columns[key])
                                      for key, idx in pairs if key in columns), strict=True))
    weights = 1 / np.bincount(cols)[cols]
    op = sparse.csr_matrix((weights, (rows, cols)), shape=(n, len(columns)))
    check(op.nnz == len(rows) and np.allclose(op.sum(axis=0), 1), "Invalid pathway memberships")
    return op


def graph():
    """Query a private, immutable copy of the checked bytes with no filesystem attachments."""
    content = require_graph()
    with closing(sqlite3.connect(":memory:")) as db:
        db.deserialize(content)
        db.execute("PRAGMA trusted_schema=OFF")
        db.execute("PRAGMA query_only=ON")
        verify_graph(db)
        genes = db.execute(GRAPH_QUERIES[0][1]).fetchall()
        n = len(genes)
        check(all(i == row[0] for i, row in enumerate(genes)), "Gene index gap")
        symbols = {symbol: i for i, _, symbol in genes if symbol}
        # FOXP1 is the sole benchmark alias whose symbol is absent in the gene table.
        # Keep this curated Ensembl mapping so reported hits retain their original column.
        alias, = (i for i, gene, symbol in genes if gene == "ENSG00000114861" and not symbol)
        check("FOXP1" not in symbols, "Ambiguous reference alias")
        symbols["FOXP1"] = alias
        physical = _layer(db, n, "PHYSICALLY_BINDS")
        dependency = _layer(db, n, "CO_ESSENTIAL")
        membership = _memberships(db.execute(GRAPH_QUERIES[2][1]).fetchall(), n)
    return Graph(physical, dependency, symbols, membership, GRAPH_CONTENT_SHA256,
                 hashlib.sha256(content).hexdigest())


@dataclass(frozen=True)
class Cohort:
    x: sparse.csr_matrix
    y: np.ndarray
    site: np.ndarray
    loss: np.ndarray

    @property
    def burden(self):
        return self.x.getnnz(axis=1)


def _clinical(path, key):
    records = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t")
        for row in rows:
            uid = row[key]
            check(uid and uid not in records and None not in row, "Invalid clinical record")
            records[uid] = row
    return records


def _assemble(path, g):
    variants, _, patient_table, sample_table = FILES
    people = _clinical(path / patient_table, "PATIENT_ID")
    samples = _clinical(path / sample_table, "SAMPLE_ID")
    candidates = defaultdict(set)
    calls = defaultdict(set)
    pattern = re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]")
    with gzip.open(path / variants, "rt", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key, tag = row["sample"], row["Tumor_Sample_Barcode"]
            if not (row["gene"] and row["effect"] and pattern.fullmatch(key)
                    and len(tag) == 28 and tag[:16] == key):
                continue
            pid = key[:12]
            sample = samples.get(key[:15])
            if not sample or pid not in people or sample["PATIENT_ID"] != pid:
                continue
            if (key[13:15] != "01" or sample["SAMPLE_TYPE"] != "Primary"
                    or sample["SOMATIC_STATUS"] != "Matched"):
                continue
            candidates[pid].add(tag)
            if not CODING.isdisjoint(row["effect"].split(";")):
                calls[tag].add(row["gene"])

    labels, sites, loss, ii, jj = [], [], [], [], []
    for pid, row in sorted(people.items()):
        if (row["SEX"] != "Female" or row["HISTORY_NEOADJUVANT_TRTYN"] != "No"
                or row["ER_STATUS_BY_IHC"] not in LABELS or not candidates[pid]):
            continue
        check(row["TISSUE_SOURCE_SITE"] == pid[5:7], "Inconsistent source site")
        # Choose a single specimen before filtering its calls by effect and graph coverage.
        symbols = calls[min(candidates[pid])]
        indices = sorted(g.symbols[symbol] for symbol in symbols if symbol in g.symbols)
        ii.extend([len(labels)] * len(indices))
        jj.extend(indices)
        labels.append(LABELS[row["ER_STATUS_BY_IHC"]])
        sites.append(pid[5:7])
        loss.append(len(symbols - g.symbols.keys()))

    x = sparse.csr_matrix((np.ones(len(jj)), (ii, jj)), shape=(len(labels), g.physical.n))
    check(x.nnz == len(jj) and x.nnz > 0, "Invalid gene incidence matrix")
    _, site = np.unique(sites, return_inverse=True)
    return Cohort(x, np.asarray(labels), site.ravel(), np.asarray(loss))


def _mixed(x, site, permille):
    """Compute out-of-site membership while keeping all training rows in the divisor."""
    check(type(permille) is int and 0 < permille < 1000, "Invalid frequency threshold")
    check(x.shape[0] == len(site) and len(np.unique(site)) >= 2 and (x.data == 1).all(),
          "Invalid profile matrix")
    totals = x.getnnz(axis=0)
    rare = np.zeros(len(site), dtype=int)
    for held_out in np.unique(site):
        test = site == held_out
        rows = x[test]
        freq = totals - rows.getnnz(axis=0)
        rare[test] = rows @ (1000 * freq < permille * int((~test).sum()))
    return (rare > 0) & (rare < x.getnnz(axis=1))


def data(path):
    """Assemble verified local inputs. The returned masks are internal to the analysis."""
    path = input_guard(path)
    g = graph()
    cohort = _assemble(path, g)
    keep = cohort.burden > 0
    groups = {
        t: np.where(_mixed(cohort.x, cohort.site, t)[keep], "mixed", "other")
        for t in (5, 10, 20)
    }
    return g, cohort, keep, groups
