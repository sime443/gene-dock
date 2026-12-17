"""Reconstruct the fixed DepMap layer from the reference matrix."""

import csv
import math
import re
from collections import defaultdict

import numpy as np

from .. import check


def _columns(labels, ids):
    by_symbol = {name: g for g, name in ids.symbols.items() if name}
    by_number = {number: g for g, number in ids.numbers.items() if number}
    columns = defaultdict(list)
    for pos, label in enumerate(labels):
        match = re.fullmatch(r"([^\s()]+)\s+\(([1-9][0-9]*)\)", label.strip())
        if not match:
            continue
        name, number = match[1].upper(), match[2]
        if name in ids.shared_symbols or number in ids.shared_numbers:
            continue
        a, b = by_symbol.get(name), by_number.get(number)
        if a and ((b and a != b) or ids.numbers[a] not in (None, number)):
            continue
        if a or b:
            columns[b or a].append(pos)
    kept = [(g, positions[0]) for g, positions in sorted(columns.items()) if len(positions) == 1]
    check(len(kept) >= 2, "Too few unique DepMap columns")
    return kept


def read_matrix(path, ids):
    missing = {"", "na", "n/a", "nan", "null"}
    seen, rows = set(), []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader, [])
        check(header and header[0].strip().lower() in ("", "modelid", "depmap_id", "model_id"),
              "Invalid DepMap header")
        selected = _columns(header[1:], ids)
        positions = [pos for _, pos in selected]
        for row in reader:
            check(len(row) == len(header), "Invalid DepMap row width")
            key = row[0].strip()
            check(key and key not in seen, "Missing or duplicate model ID")
            seen.add(key)
            values = np.array([np.nan if x.strip().lower() in missing else float(x)
                               for x in row[1:]], dtype=np.float64)
            check(not np.isinf(values).any(), "Infinite DepMap value")
            rows.append(values[positions])
    check(len(rows) >= 2, "Too few DepMap rows")
    return [g for g, _ in selected], np.stack(rows)


def _normalize(matrix):
    x = np.array(matrix, dtype=np.float64, order="F", copy=True)
    counts = len(x) - np.isnan(x).sum(axis=0)
    keep = np.flatnonzero(counts >= max(2, math.ceil(0.80 * len(x))))
    check(len(keep) >= 2, "Insufficient DepMap coverage")
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        x = np.asfortranarray(x[:, keep])
        variable = np.nanmax(x, axis=0) != np.nanmin(x, axis=0)
        keep = keep[variable]
        check(len(keep) >= 2, "Too few variable columns")
        x = np.asfortranarray(x[:, variable])
        x -= np.nansum(x, axis=0) / counts[keep]
        x[np.isnan(x)] = 0  # Mean imputation after centering.
        norm = np.linalg.norm(x, axis=0)
        check(np.isfinite(norm).all() and (norm > 0).all(), "Invalid column norm")
        x /= norm
    return keep, x


def correlations(genes, matrix):
    active, z = _normalize(matrix)
    order = np.argsort([genes[i] for i in active])
    keys = [genes[i] for i in active[order]]
    z = np.asfortranarray(z[:, order])
    pairs = {}
    for start in range(0, len(keys), 256):
        tile = z[:, start:start + 256].T @ z
        check(np.isfinite(tile).all() and np.max(np.abs(tile)) <= 1 + 1e-12,
              "Invalid Pearson correlation")
        np.clip(tile, -1, 1, out=tile)
        for i, row in enumerate(tile, start):
            magnitude = np.abs(row)
            magnitude[i] = 0
            eligible = np.flatnonzero(magnitude >= 0.35)
            best = eligible[np.argsort(-magnitude[eligible], kind="stable")[:25]]
            for j in best:
                # A pair selected from both ends takes its first signed value.
                pair = (keys[i], keys[j]) if i < j else (keys[j], keys[i])
                pairs.setdefault(pair, float(row[j]))
    check(pairs, "No qualifying DepMap correlations")

    index = {g: i for i, g in enumerate(genes)}
    ordered = sorted(pairs)
    for pos in np.linspace(0, len(pairs) - 1, min(128, len(pairs)), dtype=int):
        pair = ordered[pos]
        ref = matrix[:, [index[g] for g in pair]].copy()
        ref = np.where(np.isnan(ref), np.nanmean(ref, axis=0), ref)
        expected = float(np.corrcoef(ref.T)[0, 1])
        check(math.isclose(pairs[pair], expected, rel_tol=0, abs_tol=1e-12),
              "Reference correlation check failed")
    return pairs
