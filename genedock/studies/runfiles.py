"""Check a complete local research run without importing numerical packages."""

import csv
import hashlib
import io
import os
from pathlib import Path
import re
import stat

from .. import ROOT, check
from .catalog import CODES
from .inputs import _read, read_study
from .receipt import VERSION, _canonical, _digest, _parse, _sealed, _SHARED

_ERROR = "Local run verification failed. Check the original run folder and receipt."
_INVALID = (OSError, ValueError, TypeError, KeyError, AttributeError, UnicodeError,
            RuntimeError, OverflowError, csv.Error)
_PREVIOUS = {"fixed": ("3.4", "3.5", "3.6"), "adaptive": ("3.4", "3.5", "3.6"),
             "robustness": ("3.5", "3.6"), "shift": ("3.6",)}


def diagnostic_names(method, legacy=False):
    check(method in ("shift", "robustness"), _ERROR)
    names = {"coverage.csv", "index.html"}
    if method == "shift":
        names.update({"profiles.csv", "overlap.csv", "contrasts.csv", "associations.csv", "sites.csv"})
        if not legacy:
            names.add("scores.csv")
    else:
        names.update({"choices.csv", "comparisons.csv", "scores.csv", "diagnostics.csv", "splits.csv"})
    if not legacy:
        names.add("site-flow.csv")
    return names


def _external(path):
    p = Path(path).absolute()
    check(not any(x.is_symlink() for x in (p, *p.parents))
          and not p.resolve().is_relative_to(ROOT), _ERROR)
    return p


def _inventory(folder, expected):
    check(not folder.is_symlink() and folder.is_dir()
          and {p.name for p in folder.iterdir()} == expected, _ERROR)


def _hash_file(path):
    info = path.lstat()
    check(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, _ERROR)
    with path.open("rb") as f:
        check(os.path.samestat(info, os.fstat(f.fileno())), _ERROR)
        return hashlib.file_digest(f, "sha256").hexdigest()


def _validate_counts(counts, outcomes):
    stages = ("eligible", "mapped", "mixed", "paired_people")
    check(counts.keys() == {*stages, "eligible_sites", "mapped_sites", "informative_sites", "pairs"}
          and outcomes.keys() == set(stages)
          and all(type(x) is int and x > 0 for x in counts.values()), _ERROR)
    for stage in stages:
        row = outcomes[stage]
        check(row.keys() == {"positive", "negative"}
              and all(type(x) is int and x >= 10 for x in row.values())
              and sum(row.values()) == counts[stage], _ERROR)
    for key in ("positive", "negative"):
        values = [outcomes[s][key] for s in stages]
        check(sorted(values, reverse=True) == values, _ERROR)
    paired = outcomes["paired_people"]
    check(3 <= counts["informative_sites"] <= counts["mapped_sites"] <= counts["eligible_sites"]
          <= counts["eligible"] and counts["mapped_sites"] <= counts["mapped"]
          and counts["informative_sites"] <= min(paired.values())
          and max(paired.values()) <= counts["pairs"] <= paired["positive"]*paired["negative"],
          _ERROR)


def _context(record, split):
    """Normalise the older split-folder and single-folder receipt layouts."""
    method, version = record["method"], record["version"]
    check(record["project"] in CODES and method in _PREVIOUS
          and split == (method in ("fixed", "adaptive")), _ERROR)
    _validate_counts(record["counts"], record["outcomes"])
    legacy = version in _PREVIOUS[method]
    if legacy:
        check("receipt_sha256" not in record, _ERROR)
        if split:
            check(type(record["schema"]) is int and record["schema"] == 1, _ERROR)
            fields = ("project", "endpoint", "positive", "negative", "participants_sha256",
                      "hits_sha256", "definition_sha256")
            record["sealed_study"] = dict(schema=1, **{k:record[k] for k in fields})
            record["mode"] = "research"
        else:
            check("schema" not in record, _ERROR)
            record["graph"] = dict(snapshot_sha256=record["graph_sha256"],
                                   verified_content_sha256=None)
    else:
        check(version == VERSION and type(record["schema"]) is int and record["schema"] == 2,
              _ERROR)
        digest = record.pop("receipt_sha256")
        check(_digest(digest) and _canonical(record) == digest, _ERROR)
        selection = record["selection"]
        if method == "fixed":
            check(selection is None, _ERROR)
        else:
            n = selection["supported_pairs"]
            check(type(n) is int and 0 <= n <= record["counts"]["pairs"], _ERROR)
            status = ("supported" if n == record["counts"]["pairs"]
                      else "partial_fallback" if n else "fallback_only")
            check(selection == dict(status=status, supported_pairs=n), _ERROR)
    graph = record["graph"]
    check(graph.keys() == {"snapshot_sha256", "verified_content_sha256"}, _ERROR)
    if not split:
        check(record["graph_sha256"] == graph["snapshot_sha256"], _ERROR)
    if legacy and not split:
        check(graph["snapshot_sha256"] is None or _digest(graph["snapshot_sha256"]), _ERROR)
    else:
        check(all(_digest(x) for x in graph.values()) or all(x is None for x in graph.values()), _ERROR)

    if record["mode"] == "research":
        pattern = r"[a-f0-9]{12}" if legacy and not split else r"GD-[A-F0-9]{20}"
        check(re.fullmatch(pattern, record["run_code"]), _ERROR)
        meta = _sealed(record["sealed_study"], record["project"], record["counts"]["eligible"])
        if split:
            check(all(record[k] == v for k,v in meta.items() if k != "schema"), _ERROR)
    else:
        check(not split and record["mode"] == "synthetic" and record["run_code"] == "DEMO"
              and record["sealed_study"] is None and graph["snapshot_sha256"] is None, _ERROR)
    return legacy


def _split_outputs(folder, record, legacy):
    names = {"metrics.json"} if record["method"] == "adaptive" else set()
    if not legacy:
        names.add("index.html")
    _inventory(folder/"private", names | {"receipt.json"})
    _inventory(folder/"share", _SHARED | {"run-code.txt"})
    references = {}
    for group, selected in (("private", names), ("share", _SHARED | {"run-code.txt"})):
        sums = record[group+"_sha256"]
        check(sums.keys() == selected, _ERROR)
        references.update({group+"/"+name: sums[name] for name in selected})
    if not legacy:
        check(record["outputs"] == references, _ERROR)
    return references


def _check_flow(content, record):
    """Reconcile all sites, including those with no pairs, against the outcome totals."""
    def rows(name):
        return list(csv.DictReader(io.StringIO(content[name]), strict=True))

    flow = rows("site-flow.csv")
    counts = record["counts"]
    check(len(flow) == counts["eligible_sites"]
          and len({r["site_key"] for r in flow}) == len(flow)
          and sum(int(r["pairs"]) for r in flow) == counts["pairs"], _ERROR)
    for key, values in record["outcomes"].items():
        for label, n in values.items():
            check(sum(int(r[key+"_"+label]) for r in flow) == n, _ERROR)
    for r in flow:
        for key in record["outcomes"]:
            check(int(r[key]) == int(r[key+"_positive"]) + int(r[key+"_negative"]), _ERROR)
        check(int(r["pairs"]) == int(r["paired_people_positive"]) *
              int(r["paired_people_negative"]), _ERROR)
    if record["method"] == "shift":
        trace, gate, field = rows("sites.csv"), "pairs", "pairs"
    else:
        trace, gate, field = rows("splits.csv"), "mapped", "test_pairs"
    expected = {r["site_key"]:int(r["pairs"]) for r in flow if int(r[gate]) > 0}
    check(len(expected) == len(trace)
          and expected == {r["site_key"]:int(r[field]) for r in trace}, _ERROR)


def _check_outputs(folder, record, split, legacy):
    # Only use paths from the versioned allowlist. A receipt never specifies a path to open.
    if split:
        references = _split_outputs(folder, record, legacy)
    else:
        names = diagnostic_names(record["method"], legacy)
        _inventory(folder, names | {"receipt.json"})
        check(record["outputs"].keys() == names, _ERROR)
        references = {name:record["outputs"][name] for name in names}
    content = {}
    for name, digest in references.items():
        data = _read(folder/name)
        check(_digest(digest) and hashlib.sha256(data).hexdigest() == digest, _ERROR)
        if name.endswith((".html", ".json", ".txt", "coverage.csv", "sites.csv", "splits.csv", "site-flow.csv")):
            content[name] = data.decode("utf-8")
    tag, project = record["run_code"], record["project"]
    check(all(tag in body for name,body in content.items() if name.endswith(".html")), _ERROR)
    counts = record["counts"]
    if split:
        value = _parse(content["share/summary.json"])
        check(value["project"] == project and value["mode"] == "research"
              and value.get("method", "fixed") == record["method"]
              and content["share/run-code.txt"] == tag + "\n", _ERROR)
        if record["method"] == "adaptive":
            metrics = _parse(content["private/metrics.json"])
            check(metrics["project"] == project and metrics["mode"] == "research"
                  and metrics["status"] == value["status"]
                  and metrics["support"]["pairs"] == counts["pairs"]
                  and metrics["support"]["informative"] == counts["informative_sites"], _ERROR)
            if not legacy:
                check(record["selection"] == dict(status=value["status"],
                      supported_pairs=metrics["support"]["supported_pairs"]), _ERROR)
    else:
        if not legacy:
            _check_flow(content, record)
        row, = csv.DictReader(io.StringIO(content["coverage.csv"]), strict=True)
        check(row["study"] == project and int(row["people"]) == counts["paired_people"]
              and int(row["sites"]) == counts["informative_sites"]
              and int(row["pairs"]) == counts["pairs"], _ERROR)
        if not legacy:
            check(record["selection"] == dict(status=row["status"],
                  supported_pairs=int(row["supported_pairs"])), _ERROR)


def _check_inputs(path, record):
    people, _, meta = read_study(path, record["project"])
    counts = record["counts"]
    check(meta == record["sealed_study"] and len(people) == counts["eligible"]
          and len({site for site, _ in people.values()}) == counts["eligible_sites"]
          and sum(y for _,y in people.values()) == record["outcomes"]["eligible"]["positive"],
          _ERROR)


def verify(folder, *, inputs=None, graph=None):
    error = _ERROR
    try:
        folder = _external(folder)
        split = (folder/"private").exists()
        if split:
            _inventory(folder, {"share","private"})
            check(not (folder/"private").is_symlink(), _ERROR)
        record_path = (folder/"private" if split else folder)/"receipt.json"
        record = _parse(_read(record_path).decode("utf-8"))
        legacy = _context(record, split)
        _check_outputs(folder, record, split, legacy)
        message = [f'Verified {record["method"]} outputs against the V{record["version"]} receipt.']
        if legacy:
            message.append("Legacy format. No receipt checksum was available.")
        if record["mode"] == "synthetic":
            error = "A fictional demo has no external study or graph to verify."
            check(inputs is None and graph is None, _ERROR)
            message.append("Fictional demo. No external study or graph.")
        else:
            if inputs is not None:
                error = "Sealed study verification failed. Check the source folder against this run."
                _check_inputs(inputs, record)
                message.append("Sealed study matched.")
            else:
                message.append("Source study unchecked.")
            if graph is not None:
                error = "Graph verification failed. Supply the exact graph file used in this run."
                check(_hash_file(_external(graph)) == record["graph"]["snapshot_sha256"], _ERROR)
                message.append("Graph file matched.")
            else:
                message.append("Graph file unchecked.")
        return " ".join(message)
    except _INVALID:
        raise ValueError(error) from None
