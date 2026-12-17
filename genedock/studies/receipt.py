"""Keep a local record of each real study, isolated from files for review and sharing."""

import hashlib
import json
import os
from pathlib import Path
import re
import secrets

from .. import check, destination
from .inputs import _definition_digest, _metadata, _unique

_SHARED = {"summary.json", "index.html", "models.csv", "comparisons.csv"}
_HASHES = ("participants_sha256", "hits_sha256", "definition_sha256")


def _digest(value):
    return type(value) is str and re.fullmatch("[0-9a-f]{64}", value)


def _parse(text):
    """Reject duplicate fields, NaN, infinities and decimals overflowing to infinity."""
    check(type(text) is str, "Expected JSON text.")
    try:
        obj = json.loads(text, object_pairs_hook=_unique)
        check(type(obj) is dict and obj, "Expected a JSON object.")
        json.dumps(obj, allow_nan=False)
    except (ValueError, RecursionError):
        raise ValueError("Invalid study result object.") from None
    return obj


def _counts(study):
    """Count people once per stage even when many comparisons share a person."""
    import numpy as np
    from ..metrics import pairs

    mixed = study.mixed[10]
    a, b, groups = pairs(study.y, study.s, mixed)
    labels = {"eligible": study.c.y, "mapped": study.y, "mixed": study.y[mixed],
              "paired_people": study.y[np.unique(np.r_[a, b])]}
    counts = {key: len(y) for key, y in labels.items()}
    counts.update(eligible_sites=len(np.unique(study.c.site)), mapped_sites=len(study.sites),
                  informative_sites=len(np.unique(groups)), pairs=len(a))
    outcomes = {k: dict(positive=int((y == 1).sum()), negative=int((y == 0).sum()))
                for k, y in labels.items()}
    return counts, outcomes


def _sums(files):
    return {name: hashlib.sha256(files[name].encode("utf-8")).hexdigest()
            for name in sorted(files)}


VERSION = "3.7"


def new_code():
    return "GD-" + secrets.token_hex(10).upper()


def _canonical(record):
    """A local consistency check. Anyone able to replace the record can recompute it."""
    return hashlib.sha256(json.dumps(record, sort_keys=True, allow_nan=False,
                                     separators=(",", ":")).encode("ascii")).hexdigest()


def _sealed(meta, project, n):
    record = _metadata(json.dumps(meta).encode("utf-8"), project)
    check(all(_digest(record[k]) for k in _HASHES)
          and record["definition_sha256"] == _definition_digest(record),
          "Receipt requires a sealed study definition.")
    if "import_counts" in record:
        check(sum(record["import_counts"].values()) == n and _digest(record["import_sha256"]),
              "Import totals disagree with eligibility.")
    return record


def _base(meta, study, method, project, tag):
    """Use the verified in-memory snapshot rather than rereading any source files."""
    graph = dict(verified_content_sha256=study.g.verified_content_sha256,
                 snapshot_sha256=study.g.snapshot_sha256)
    check(all(_digest(v) for v in graph.values()) or all(v is None for v in graph.values()),
          "Invalid graph provenance.")
    counts, outcomes = _counts(study)
    record = None if meta is None else _sealed(meta, project, counts["eligible"])
    if record is None:
        check(tag == "DEMO" and graph["snapshot_sha256"] is None, "Invalid demo provenance.")
    else:
        check(re.fullmatch(r"GD-[0-9A-F]{20}", tag), "Invalid research run code.")
    return dict(schema=2, version=VERSION, selection=None, mode="research" if record else "synthetic",
                method=method, project=project, run_code=tag, sealed_study=record,
                counts=counts, outcomes=outcomes, graph=graph)


def _encode(record):
    return json.dumps(dict(record, receipt_sha256=_canonical(record)),
                      indent=2, allow_nan=False) + "\n"


def diagnostic_receipt(files, meta, study, method, code, tag):
    """Bind a self-contained private diagnostic report to the same receipt schema."""
    import csv
    from .runfiles import diagnostic_names
    check(files.keys() == diagnostic_names(method), "Unexpected diagnostic output set.")
    record = _base(meta, study, method, code, tag)
    row, = csv.DictReader(files["coverage.csv"].splitlines(), strict=True)
    check(int(row["pairs"]) == record["counts"]["pairs"]
          and int(row["people"]) == record["counts"]["paired_people"]
          and int(row["sites"]) == record["counts"]["informative_sites"]
          and row["study"] == code, "Coverage differs from the diagnostic receipt.")
    record["selection"] = dict(status=row["status"], supported_pairs=int(row["supported_pairs"]))
    # Compatibility with readers of the previous single-folder format.
    record.update(graph_sha256=record["graph"]["snapshot_sha256"], outputs=_sums(files))
    return _encode(record)


def verify_run(folder, *, inputs=None, graph=None):
    """Read-only, standard-library verification. Report no sensitive values on failure."""
    from .runfiles import verify
    return verify(folder, inputs=inputs, graph=graph)


def _private_page(record, summary, metrics, study):
    from html import escape
    from .. import CONTRASTS
    from ..series.report import table
    from .adaptive_report import CSS, STATUS
    from .local_report import flow_panel, site_flow

    meta = record["sealed_study"]
    flow = flow_panel(site_flow(study, meta), meta)
    counts = record["counts"]
    draws = ("all ordered site resamples" if counts["informative_sites"] <= 6
             else "10,000 site resamples in an order independent of site names")
    if record["method"] == "adaptive":
        from .adaptive import COMPARISONS
        support = metrics["support"]
        check(support["pairs"] == counts["pairs"]
              and support["informative"] == counts["informative_sites"],
              "Disagreement between model support and receipt.")
        state = summary["status"]
        evidence = (f'{support["supported_pairs"]:,} of {counts["pairs"]:,} pairs supported '
                    f'selection. {STATUS[state]}')
        comparisons = {k: COMPARISONS[k] for k in
                       ("primary", "adaptive_base", "adaptive_genes", "gene_physical_genes")}
        if state == "fallback_only":
            evidence += " Use the fixed comparisons in the rounded report."
    else:
        evidence = "All four methods were fixed before fitting. No selector ran."
        comparisons = CONTRASTS

    def name(k):
        return {"anchor":"Baseline", "genes":"Exact genes",
                "gene_physical":"Genes + physical"}.get(k, k.title())

    def signed(x):
        return f"{x:+.3f}".replace("-", "−") if x else "0.000"

    rows = []
    for key, (u, v) in comparisons.items():
        d = summary["comparisons"][key]
        pair = f"{name(u)} − {name(v)}"
        if d is None:
            rows.append((pair, "—", "—", "Unavailable", "—"))
        else:
            scores = [f'{summary["models"][k]:.3f}' for k in (u, v)]
            rows.append((pair, *scores, signed(d["delta"]), " to ".join(map(signed, d["fixed_95"]))))
    cols = ("Comparison", "First AUROC", "Second AUROC", "Change", "95% interval")
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Gene Dock V{VERSION} | Private study</title>
<style>{CSS}body{{overflow-wrap:anywhere}}a{{color:#006e61}}</style></head><body><main>
<header><div><span>GENE DOCK / V{VERSION}</span><span>{record["project"]} · {record["method"]}</span></div>
<h1>{escape(meta["endpoint"])}</h1>
<p><b>Positive</b> · {escape(meta["positive"])}<br><b>Negative</b> · {escape(meta["negative"])}</p>
<p class="warning"><b>Private research record</b> · {record["run_code"]}<br>
Keep this folder local. Review the separate share folder before distributing any results.</p></header>
{flow}
<article><h2>How well did the models rank the recorded outcome?</h2>
<p>{counts["paired_people"]:,} people contributed {counts["pairs"]:,} pairs across
{counts["informative_sites"]:,} sites. {evidence}</p>
{table(cols,rows,"Ranking by method")}
<p>AUROC measures the fraction of within-site ranking points earned. A higher score for the
positive case earns one point and ties earn half. One person can contribute to many pairs.
Positive changes favour the first method. Scores and differences round separately.</p>
<small>Intervals use {draws} with predictions held fixed. They omit uncertainty from refitting.
Use this analysis for exploratory research.</small></article>
<footer>Compare the code on the <a href="../share/index.html">rounded report</a> with this
private record. Keep receipt.json with these files for local verification.</footer></main></body></html>
"""


def _write_new(folder, groups):
    """Exclusive, owner-only creation with rollback of this operation's files."""
    path = Path(folder).absolute()
    check(not any(p.is_symlink() for p in (path, *path.parents)),
          "Choose a new output directory without links.")
    out = destination(path)
    out.mkdir(mode=0o700, parents=True)
    made, written = [out], []
    try:
        for group, files in groups:
            directory = out / group
            directory.mkdir(mode=0o700)
            made.append(directory)
            for name, text in files.items():
                item = directory / name
                with open(item, "xb", opener=_owner_only) as stream:
                    written.append(item)
                    stream.write(text.encode("utf-8"))
    except BaseException:
        for item in reversed(written):
            item.unlink(missing_ok=True)
        for directory in reversed(made):
            directory.rmdir()
        raise


def _owner_only(path, flags):
    return os.open(path, flags, 0o600)


def publish(out, files, meta, study, method, *, private_files=None):
    """Write a sealed local run. Only the neutral random code joins both folders."""
    check(method in ("fixed", "adaptive"), "Unknown local study method.")
    check(type(files) is dict and files.keys() == _SHARED
          and all(type(v) is str for v in files.values())
          and files["index.html"].count("</header>") == 1, "Unexpected study outputs.")
    private, metrics = {}, None
    if private_files is not None:
        check(method == "adaptive" and type(private_files) is dict
              and private_files.keys() == {"metrics.json"}, "Unexpected private output.")
        private = dict(private_files)
        metrics = _parse(private["metrics.json"])
    summary = _parse(files["summary.json"])
    check(summary.get("mode") == "research" and summary.get("method", "fixed") == method
          and type(summary.get("project")) is str, "Unexpected research summary.")
    if method == "adaptive":
        from .adaptive_report import render
        check(metrics is not None, "Adaptive studies need private metrics.")
        check(render(metrics) == files, "Adaptive outputs disagree with private metrics.")
    else:
        from .reports import render
        check(render(summary) == files, "Fixed outputs disagree with summary.")
    code = new_code()
    shared = dict(files)
    shared["run-code.txt"] = code + "\n"
    shared["index.html"] = shared["index.html"].replace(
        "</header>", f"<p><small>Run code {code}</small></p></header>")
    record = _base(meta, study, method, summary["project"], code)
    if metrics:
        record["selection"] = dict(status=summary["status"],
                                   supported_pairs=metrics["support"]["supported_pairs"])
    private["index.html"] = _private_page(record, summary, metrics, study)
    # Retain the V3.4 names alongside the common schema for older local readers.
    record.update({k:v for k,v in record["sealed_study"].items() if k != "schema"})
    record.update(share_sha256=_sums(shared), private_sha256=_sums(private))
    record["outputs"] = {group + "/" + name: digest
                         for group in ("private", "share")
                         for name, digest in record[group + "_sha256"].items()}
    private["receipt.json"] = _encode(record)
    _write_new(out, (("private", private), ("share", shared)))
    return code
