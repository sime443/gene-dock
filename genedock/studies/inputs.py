"""Validate an external study and assemble its binary gene profiles."""

import csv
import hashlib
import io
import json
import os
import re
import stat
from pathlib import Path

from .. import ROOT
from . import provenance

SYMBOL = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")
MISSING = {"unknown", "na", "n/a", "none", "null", "nan", ".", "-", "0"}
_PINS = {"participants.csv": "participants_sha256", "hits.csv": "hits_sha256"}
_FILES = {"study.json", *_PINS}
_TEXT = ("endpoint", "positive", "negative")
_DEFINITION = {"schema", "project", *_TEXT}
_FIELDS = {*_DEFINITION, *_PINS.values(), "definition_sha256"}
_IMPORT = {"import_sha256", "import_counts"}
_ERROR = "Invalid study inputs"


class InputProblem(ValueError):
    """Safe diagnostic without file paths, IDs, label values or source text."""


def check(condition, message):
    if not condition:
        raise InputProblem(message)


def _read(path):
    info = path.lstat()
    check(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, "Use regular files without links.")
    with path.open("rb") as stream:
        check(os.path.samestat(info, os.fstat(stream.fileno())), _ERROR)
        return stream.read()


def _unique(pairs):
    obj = dict(pairs)
    check(len(obj) == len(pairs), _ERROR)
    return obj


def _metadata(raw, code):
    try:
        meta = json.loads(raw.decode("utf-8"), object_pairs_hook=_unique)
    except (ValueError, RecursionError):
        raise InputProblem("Check study.json for malformed UTF-8 JSON or repeated keys.") from None
    check(isinstance(meta, dict) and type(meta.get("schema")) is int
          and meta["schema"] in (1, 2), "Check the study.json schema.")
    imported = meta["schema"] == 2
    check(meta.keys() == (_FIELDS | _IMPORT if imported else _FIELDS),
          "Check the study.json field names.")
    if imported:
        check(provenance.valid_summary(meta), "Check the import fields in study.json.")
    check(re.fullmatch("[A-Z]{2,4}", code) and meta["project"] == code, "Project code disagrees with study.json.")
    for key in _TEXT:
        value = meta[key]
        check(isinstance(value, str) and 0 < len(value) <= 120
              and value == value.strip() and value.isprintable(), "Complete all three outcome fields with 1 to 120 printable characters.")
    check(meta["positive"].casefold() != meta["negative"].casefold(), "The two outcome definitions must differ.")
    return meta


def _definition_digest(meta):
    keys = _DEFINITION | _IMPORT if meta["schema"] == 2 else _DEFINITION
    definition = {key: meta[key] for key in keys}
    encoded = json.dumps(definition, ensure_ascii=True, separators=(",", ":"), sort_keys=True)
    return hashlib.sha256(encoded.encode("ascii")).hexdigest()


def _digests(data, meta):
    pins = {field: hashlib.sha256(data[name]).hexdigest() for name, field in _PINS.items()}
    pins["definition_sha256"] = _definition_digest(meta)
    return pins


def _rows(raw, header, name):
    check(not raw.startswith(b"\xef\xbb\xbf"),
          f"{name} header. Export UTF-8 without a byte order mark (BOM).")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        raise InputProblem(f"{name} encoding. Export UTF-8 without a byte order mark.") from None
    rows = csv.reader(io.StringIO(text, newline=""), strict=True)
    try:
        check(next(rows, None) == header,
              f"{name} header. Expected {','.join(header)} in this order.")
        for row in rows:
            location = f"{name} line {rows.line_num}."
            check(len(row) == len(header), f"{location} Expected {len(header)} columns.")
            yield location, row
    except csv.Error:
        raise InputProblem(f"{name} near line {rows.line_num}. Check CSV formatting.") from None


def _parse(data, code):
    people = {}
    header = ["person_id", "project", "site", "label"]
    for where, (pid, project, site, label) in _rows(data["participants.csv"], header, "participants.csv"):
        check(re.fullmatch("P[0-9]{6}", pid) and pid not in people,
              f"{where} Expected one unique local ID per participant.")
        check(project == code and re.fullmatch("S[0-9]{3}", site) and label in {"0", "1"},
              f"{where} Check the project, site code and binary label.")
        people[pid] = site, int(label)
    check({label for _, label in people.values()} == {0, 1}, "Both outcome groups are required.")
    check(len({site for site, _ in people.values()}) >= 3, "At least three sites are required.")

    hits = {pid: set() for pid in people}
    for where, (pid, gene) in _rows(data["hits.csv"], ["person_id", "gene"], "hits.csv"):
        check(pid in hits, f"{where} Participant absent from participants.csv.")
        check(gene not in hits[pid], f"{where} Duplicate participant and gene pair.")
        check(SYMBOL.fullmatch(gene) and gene.lower() not in MISSING
              and "TCGA-" not in gene.upper(), f"{where} Invalid gene symbol.")
        hits[pid].add(gene)
    return people, hits


def _write_pins(folder, data, meta):
    # Recheck all inputs, including the optional ledger, immediately before
    # replacing the blank template in a single filesystem operation.
    temp = folder / ".study.json.tmp"
    fd = os.open(temp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write((json.dumps(meta, indent=2) + "\n").encode("utf-8"))
        check({p.name for p in folder.iterdir()} == set(data) | {temp.name}, _ERROR)
        check(all(_read(folder / name) == raw for name, raw in data.items()), _ERROR)
        temp.replace(folder / "study.json")
    finally:
        temp.unlink(missing_ok=True)


def _load(folder, code, *, sealing):
    try:
        folder = Path(folder).absolute()
        check(not any(p.is_symlink() for p in (folder, *folder.parents)), _ERROR)
        check(folder.is_dir() and not folder.resolve().is_relative_to(ROOT), _ERROR)
        data = {"study.json": _read(folder / "study.json")}
        meta = _metadata(data["study.json"], code)
        imported = meta["schema"] == 2
        names = _FILES | {"import.json"} if imported else _FILES
        check({p.name for p in folder.iterdir()} == names,
              "Keep study.json, participants.csv, hits.csv and import.json together for MAF imports."
              if imported else "Use only study.json, participants.csv and hits.csv.")
        data.update({name: _read(folder / name) for name in names - {"study.json"}})
        for field, digest in _digests(data, meta).items():
            check(meta[field] == ("" if sealing else digest),
                  "Sealing requires three blank hashes." if sealing else
                  "Unexpected checksum. Check the study definition and both tables.")
            meta[field] = digest
        people, hits = _parse(data, code)
        if imported:
            try:
                provenance.verify(data["import.json"], meta, people, hits)
            except ValueError as exc:
                raise InputProblem(str(exc)) from None
        if sealing:
            _write_pins(folder, data, meta)
        return people, hits, meta
    except InputProblem:
        raise
    except (OSError, ValueError, TypeError, RuntimeError, csv.Error):
        # Parser and filesystem exceptions may contain private fields or paths.
        raise ValueError(_ERROR) from None


def read_study(folder, code):
    """Return tables and private metadata from one verified, sealed input snapshot."""
    return _load(folder, code, sealing=False)


def read_inputs(folder, code):
    """Return only the two tables for callers that do not need a private receipt."""
    people, hits, _ = read_study(folder, code)
    return people, hits


def seal(folder, code):
    """Fill three previously blank SHA-256 fields after validating the study."""
    _load(folder, code, sealing=True)


def assemble(people, hits, graph):
    """Return a binary Cohort in local ID order, including all zero-hit rows."""
    import numpy as np
    from scipy import sparse

    from ..cohort import Cohort

    labels, sites, loss, rows, cols = [], [], [], [], []
    for i, (pid, (site, label)) in enumerate(sorted(people.items())):
        genes = set(hits.get(pid, ()))
        mapped = [graph.symbols[g] for g in genes if g in graph.symbols]
        indices = sorted(set(mapped))
        rows.extend([i] * len(indices))
        cols.extend(indices)
        labels.append(label)
        sites.append(site)
        loss.append(len(genes) - len(mapped))

    x = sparse.csr_matrix((np.ones(len(cols)), (rows, cols)),
                          shape=(len(labels), graph.physical.n))
    _, site = np.unique(sites, return_inverse=True)
    return Cohort(x, np.asarray(labels), site.ravel(), np.asarray(loss))
