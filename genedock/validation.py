"""Plan a separate, source-only prostate comparison. All research outputs stay private."""

import argparse
from copy import deepcopy
from decimal import Decimal, DecimalException
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sqlite3

from . import ROOT, check, destination, sha
from .adaptive.preflight import separate_roots
from .studies.inputs import _read, _unique, read_study
from .studies.workspace import write_new

LABELS = dict(endpoint="Gleason pattern sum", positive="8-10", negative="4-7")
REVIEW = ("previously_unused_target", "tcga_overlap_excluded", "primary_untreated_prostate",
          "comparable_somatic_coverage", "two_recorded_gleason_patterns", "real_collection_sites")
RELEASE = "3.7"
DECISION_RULE = "3.7"
# Do not rewrite previously locked plans or their bound digests.
LEGACY = dict(version="3.4", source="TCGA-PRAD", target_definition=LABELS,
             models=["anchor", "genes", "physical", "gene_physical"],
             primary="gene_physical minus genes", weight="within-site pairs",
             interval="10000 fixed-prediction site bootstrap draws, percentile 95%",
             stability="positive equal-site change and positive minimum site-omission change")
FIXED = dict(deepcopy(LEGACY), version="3.7", decision_rule=DECISION_RULE,
             interval="fixed-prediction site bootstrap, linear percentile 95%, "
                      "exact through 6 sites, otherwise 10000 canonical draws",
             precision="exact gain and interval width against inclusive decimal thresholds")


def build_plan():
    return dict(fixed=deepcopy(FIXED), cohort_reference="", overlap_review="", minimum_gain=None,
                maximum_interval_width=None, verified={k: False for k in REVIEW})


def validate_plan(plan, *, locked=False):
    check(type(plan) is dict and plan.keys() == build_plan().keys()
          and (plan["fixed"] == FIXED or (locked and plan["fixed"] == LEGACY)),
          "Use the current fixed study design for new plans or an unchanged locked plan.")
    for key in ("cohort_reference", "overlap_review"):
        v = plan[key]
        check(type(v) is str and 1 <= len(v.strip()) <= 400 and v.isprintable(),
              "Describe the independent cohort and overlap review without case identifiers.")
    for key in ("minimum_gain", "maximum_interval_width"):
        v = plan[key]
        limit = 1 if key == "minimum_gain" else 2
        check(type(v) in (float, int) and 0 < v <= limit and math.isfinite(v),
              "Set a positive AUROC gain and a positive maximum interval width.")
    status = plan["verified"]
    check(type(status) is dict and status.keys() == set(REVIEW) and
          all(status[key] is True for key in REVIEW), "Unresolved cohort compatibility checks.")


def protocol(path, lock=False, *, bound=False):
    """A local content lock cannot prove date, independence or preregistration."""
    root = Path(path).absolute()
    separate_roots(root)
    check(root.is_dir() and not root.resolve().is_relative_to(ROOT), "Use a private external plan.")
    files = {"protocol.json"} if lock else {"protocol.json", "protocol.sha256"}
    present = {p.name for p in root.iterdir()}
    if bound:
        files.update(("binding.json", "binding.sha256"))
        check(files <= present,
              "Missing plan or input binding. Bind the verified inputs before running.")
    check(present == files, "Unexpected plan folder or lock state.")
    raw = _read(root / "protocol.json")
    try:
        plan = json.loads(raw.decode("utf-8"), object_pairs_hook=_unique)
    except (UnicodeError, ValueError, RecursionError):
        raise ValueError("Invalid protocol JSON.") from None
    validate_plan(plan, locked=not lock)
    if plan["fixed"] == FIXED:
        # Avoid silently changing a threshold whose JSON literal would round
        # during conversion. The recorded float's shortest decimal is binding.
        try:
            exact = json.loads(raw, parse_float=Decimal)
        except (DecimalException, ValueError, RecursionError):
            raise ValueError("Invalid protocol threshold.") from None
        for field in ("minimum_gain", "maximum_interval_width"):
            check(exact[field] == Decimal(str(plan[field])),
                  "Use AUROC thresholds that round-trip as decimal JSON numbers.")
    digest = hashlib.sha256(raw).hexdigest()
    pin = root / "protocol.sha256"
    if lock:
        check(_read(root / "protocol.json") == raw, "Plan changed while locking.")
        with pin.open("xb") as f:
            f.write((digest + "\n").encode("ascii"))
    else:
        check(_read(pin) == (digest + "\n").encode("ascii"), "Protocol changed after locking.")
    return plan, digest


def assess(results, gain, width):
    """Use exact score ratios. Direct callers can also pass decimal summaries."""
    d = results["differences"]["primary"]
    info = results.get("resampling")
    if info is None:
        delta = Fraction(str(d["delta"]))
        low, high = (Fraction(str(x)) for x in d["fixed"])
    else:
        delta, low, high = (Fraction(info[k]) for k in ("gain", "lower", "upper"))
        check(info["primary"] == "primary" and float(delta) == d["delta"]
              and [float(low), float(high)] == d["fixed"]
              and high-low == Fraction(info["width"]), "Inconsistent decision inputs.")
    return dict(minimum_gain=delta >= Fraction(str(gain)), interval_above_zero=low > 0,
                precision=high-low <= Fraction(str(width)), equal_site_positive=d["equal"] > 0,
                every_omission_positive=d["omit"][0] > 0)


def simulation_warning(info, width):
    """Report threshold sensitivity separately from the five planned checks."""
    variation = info["rank_sensitivity"]
    if variation is None:
        return None
    a, b = map(Fraction, variation["lower_limits"])
    c, d = map(Fraction, variation["widths"])
    lower = a <= 0 < b
    precision = c <= Fraction(str(width)) < d
    return dict(borderline=lower or precision,
                interval_above_zero_sensitive=lower, precision_sensitive=precision)


def synthetic():
    import numpy as np
    from .cohort import Cohort
    from .studies.inputs import assemble
    from .studies.synthetic import fixture
    from .studies.inputs import seal
    from tempfile import TemporaryDirectory

    g, files = fixture("PRAD")
    with TemporaryDirectory() as temp:
        folder = Path(temp).resolve() / "toy"
        write_new(folder, files)
        seal(folder, "PRAD")
        people, hits, _ = read_study(folder, "PRAD")
    cohort = assemble(people, hits, g)
    def part(sl, sites):
        return Cohort(cohort.x[sl], cohort.y[sl], sites, cohort.loss[sl])
    source = part(slice(0, 120), cohort.site[:120])
    target = part(slice(120, None), np.repeat(np.arange(4), 10))
    return source, target, g


def load_studies(tcga, target_dir):
    from .series.selection import read_selection
    from .studies.inputs import assemble
    from .cohort import graph
    snapshot = os.environ.get("GENE_DOCK_GRAPH")
    if snapshot:
        path = Path(snapshot)
        separate_roots(path)
        check(path.is_file() and path.stat().st_nlink == 1, "Use a regular graph file without links.")
    people, hits, meta = read_study(target_dir, "PRAD")
    check(all(meta[k] == v for k, v in LABELS.items()), "Target endpoint or direction differs.")
    manifest = _read(target_dir / "study.json")
    check(json.loads(manifest, object_pairs_hook=_unique) == meta, "Target changed while loading.")
    source = read_selection(tcga, "PRAD")
    g = graph()
    inputs = fingerprints(meta, manifest, g)
    return source.cohort(g), assemble(people, hits, g), g, inputs


def fingerprints(meta, manifest, graph):
    """Describe only the snapshots verified during loading. Never record local paths."""
    from .series.sources import sources, _names
    # read_selection verifies the bytes of all four files against this pinned catalogue.
    catalogue = sources()
    digest = graph.snapshot_sha256
    check(isinstance(digest, str) and re.fullmatch("[0-9a-f]{64}", digest),
          "Missing graph fingerprint.")
    return dict(target_sha256={k: v for k, v in meta.items() if k.endswith("_sha256")},
                target_manifest_sha256=hashlib.sha256(manifest).hexdigest(),
                graph_sha256=digest, source="TCGA-PRAD",
                training_catalog_sha256=sha(ROOT / "series" / "inputs.json"),
                training_files_sha256={k: catalogue[k]["sha256"] for k in _names("PRAD")})


def binding(path, protocol_digest, inputs, *, create):
    """Create once or compare the canonical record to the actual in-memory inputs."""
    record = dict(schema=1, protocol_sha256=protocol_digest, **inputs)
    raw = (json.dumps(record, sort_keys=True, indent=2) + "\n").encode("ascii")
    digest = hashlib.sha256(raw).hexdigest()
    pin = (digest + "\n").encode("ascii")
    expected = ((path / "binding.json", raw), (path / "binding.sha256", pin))
    # Verify the plan again after the input reads, before committing or comparing.
    check(protocol(path, bound=not create)[1] == protocol_digest,
          "Protocol changed during input verification.")
    if create:
        written = []
        try:
            for file, data in expected:
                with file.open("xb") as stream:
                    written.append(file)
                    stream.write(data)
        except BaseException:
            for file in written:
                file.unlink(missing_ok=True)
            raise
    check(all(_read(file) == data for file, data in expected),
          "Plan, inputs or binding changed. Restore the reviewed files before scoring.")
    return digest


def _document(result, criteria, gain, width, demo, protocol_version):
    from .adaptive.report import RECIPES
    from .series.report import table
    from .studies.adaptive_report import CSS
    sample = result["sample"]
    d = result["differences"]["primary"]
    mode = ("Synthetic rehearsal · No biological inference" if demo else
            "Private research run · Independence reported by the study team")
    status = ("Illustrative checks only" if demo else
              "All planned checks met" if all(criteria.values()) else
              "One or more planned checks were missed")
    info = result["resampling"]
    warning = simulation_warning(info, width)
    if warning is None:
        method = f'Exact enumeration of all {info["draws"]:,} ordered site resamples.'
        caution = ""
    else:
        method = (f'{info["draws"]:,} simulated site resamples. Site counts and point differences '
                  'determine the order independently of site names.')
        ranks = info["rank_sensitivity"]
        shift = ranks["rank_offset"]
        if warning["borderline"]:
            lower = [float(Fraction(x)) for x in ranks["lower_limits"]]
            widths = [float(Fraction(x)) for x in ranks["widths"]]
            caution = (f'<p class="warning">Borderline simulation result. Moving the percentile ranks '
                       f'by up to {shift} draws changes a check. Lower limits range from '
                       f'{lower[0]:+.6g} to {lower[1]:+.6g} and widths from '
                       f'{widths[0]:.6g} to {widths[1]:.6g}. Review the private JSON before interpretation.</p>')
        else:
            caution = (f'<p>Moving the percentile ranks by up to {shift} draws left the check '
                       'outcomes unchanged.</p>')
    if protocol_version == LEGACY["version"]:
        method += (" Legacy plan retained. The draw count is unchanged. Canonical ordering and "
                   "exact threshold comparisons can yield a different verdict than earlier software.")
    rows = [(RECIPES[name], f'{r["auc"]:.5f}', f'{r["equal"]:.5f}') for name, r in result["models"].items()]
    items = (f"Gain at least {gain}", "Lower interval limit above zero",
             f"Interval width at most {width}", "Equal-site gain above zero",
             "Gain above zero after omitting each scoring site")
    checks = [(label, "Met" if ok else "Missed") for label, ok in zip(items, criteria.values(), strict=True)]
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'">
<title>Gene Dock V{RELEASE} | Fixed prostate comparison</title><style>{CSS}</style></head>
<body><main><header><div>GENE DOCK / V{RELEASE}</div><h1>Fixed prostate comparison</h1>
<p class="warning">{mode}</p></header><article><h2>Genes + physical minus exact genes</h2>
<p>{"Fictional labels 1 vs 0." if demo else "Gleason pattern sum 8–10 vs 4–7."} Positive changes favour the blend.</p>
<div class="value">{d['delta']:+.5f}</div>
<p>95% fixed-score interval {d['fixed'][0]:+.5f} to {d['fixed'][1]:+.5f}. Equal-site change {d['equal']:+.5f}.</p>
<p>Of {sample['eligible']} eligible people, {sample['mapped']} had mapped genes and {sample['mixed']} had
both common and rare changes. Scoring used {sample['paired_people']} people
({sample['positive']} positive and {sample['negative']} negative) in {sample['informative_sites']} informative sites
and {sample['pairs']} positive–negative pairs. The largest site supplied {sample['maximum_share']:.1%} of pairs.</p>
{table(("Fixed model","AUROC","Equal-site AUROC"), rows, "Model scores")}</article>
<article><h2>{status}</h2>{caution}
<p>Protocol {protocol_version} · Decision rule {DECISION_RULE}. {method}</p>
<p>Interval width {float(Fraction(info['width'])):.6g}. Smallest gain after removing one scoring site
{d['omit'][0]:+.5f}.</p>
{table(("Study rule","Outcome"), checks, "Planned criteria")}
<p>The primary comparison uses exact gain and width fractions in the private JSON and inclusive
decimal thresholds. Displayed estimates are rounded. Resampling holds the source fit and target
predictions fixed. These checks cannot establish performance on new training data.</p></article>
<footer>Research only. These checks cannot change the default. Keep this output private.</footer>
</main></body></html>
"""


def execute(args):
    if args.action == "init":
        separate_roots(args.plan)
        write_new(args.plan, {"protocol.json": json.dumps(build_plan(), indent=2) + "\n"})
        print("Fill the private plan before examining target scores. See docs/VALIDATION.md.")
        return
    if args.action == "lock":
        protocol(args.plan, lock=True)
        print("Protocol locked. Retain a separate copy of the plan and its digest.")
        return
    demo = args.action == "demo"
    if demo:
        separate_roots(args.output)
        output = destination(args.output)
        source, target, g = synthetic()
        gain, width = .01, .04
        protocol_version = FIXED["version"]
        audit = dict(mode="synthetic", version=RELEASE)
    else:
        creating = args.action == "bind"
        folders = (args.plan, args.tcga, args.target)
        if creating:
            separate_roots(*folders)
        else:
            separate_roots(*folders, args.output)
            output = destination(args.output)
        plan, digest = protocol(args.plan, bound=not creating)
        protocol_version = plan["fixed"]["version"]
        if protocol_version == LEGACY["version"]:
            print("Legacy plan. Retaining 10,000 draws with canonical order and exact comparisons.")
        source, target, g, inputs = load_studies(args.tcga, args.target)
        bound = binding(args.plan, digest, inputs, create=creating)
        if creating:
            print("Inputs bound. Retain the private binding and checksum separately. No model fitted.")
            return
        gain, width = plan["minimum_gain"], plan["maximum_interval_width"]
        audit = dict(mode="research", version=RELEASE, protocol_sha256=digest,
                     binding_sha256=bound, definition=LABELS, **inputs,
                     independence="Reported by the researcher. No cross-cohort identifier linkage.")
    from .studies.validation import evaluate
    result = evaluate(source, target, g, legacy=protocol_version == LEGACY["version"])
    check(list(result["models"]) == FIXED["models"], "Unexpected model list")
    criteria = assess(result, gain, width)
    warning = simulation_warning(result["resampling"], width)
    payload = dict(**audit, protocol_version=protocol_version, decision_rule=DECISION_RULE,
                   simulation_warning=warning, minimum_gain=gain, maximum_interval_width=width, results=result,
                   checks=criteria, all_planned_checks_met=None if demo else all(criteria.values()))
    write_new(output, {"index.html": _document(result, criteria, gain, width, demo, protocol_version),
                       "private-results.json": json.dumps(payload, indent=2, allow_nan=False) + "\n"})
    print("Synthetic rehearsal only." if demo else "Private retrospective comparison complete.")
    if warning and warning["borderline"]:
        print("Borderline simulation result. Review the sensitivity warning before interpretation.")
    print("Review index.html locally. No model or default was changed.")


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(prog="python -m genedock.validation", description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    for key, help_text in (
        ("init", "Start a private protocol before examining the results"),
        ("lock", "Fix the protocol and decision criteria"),
        ("bind", "Record the exact reviewed inputs without fitting any models"),
        ("run", "Verify the bound inputs and run the planned comparison"),
        ("demo", "Try the comparison on fictional data"),
    ):
        p = sub.add_parser(key, help=help_text)
        if key != "demo":
            p.add_argument("plan", type=Path)
        if key in ("bind", "run"):
            p.add_argument("tcga", type=Path)
            p.add_argument("target", type=Path)
        if key in ("run", "demo"):
            p.add_argument("output", type=Path)
    try:
        execute(parser.parse_args())
    except ImportError:
        parser.error("Install the numerical dependencies for model fitting.")
    except (OSError, sqlite3.Error, KeyError, UnicodeError, RuntimeError, OverflowError):
        parser.error("Check the private inputs and external folder permissions.")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
