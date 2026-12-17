"""Private study and rehearsal. No download or comparison with a published target."""

from copy import deepcopy

import numpy as np
from threadpoolctl import threadpool_limits

from .. import check
from ..adaptive.report import RECIPES
from ..diagnostics.folds import Evaluation
from ..series.analysis import operators
from ..series.report import bounds, fmt, table
from ..series.results import csv_text
from ..studies.adaptive import demo_study
from ..studies.adaptive_report import CSS
from ..studies.catalog import profile
from ..studies.inference import site_interval
from ..studies.inputs import read_study
from ..studies.local_report import (attach_keys, flow_csv, flow_panel, interval_note,
                                    outcome, site_flow, support_notice, support_panel)
from ..studies.preflight import forecast, warn
from ..studies.receipt import diagnostic_receipt, new_code
from . import ALL, CONTRASTS, POLICIES
from .analysis import evaluate
from .results import tables, validate_row

NAMES = dict(RECIPES, guarded="Guarded", restricted="Restricted")


def _project(r, trace):
    """Publish only supported estimates in private tables and handle tied maxima."""
    data = deepcopy(r)
    active = [t for t in trace if t["test_pairs"]]
    top = [t for t in active if t["test_pairs"] == r["largest_pairs"]]
    for name, model in data["models"].items():
        if len(top) > 1 or (name in POLICIES and not top[0]["supported"]):
            model["largest"] = None
        if name in POLICIES and not r["supported_pairs"]:
            model.update(points=None, auc=None)
    n = [t["test_pairs"] for t in active]
    for key,(a,b) in CONTRASTS.items():
        d = data["differences"][key]
        if not r["supported_pairs"]:
            d.update(delta=None, equal=None, gained=None, lost=None,
                     fixed=[None, None], omit=[None, None])
        else:
            net = [t["points_"+a] - t["points_"+b] for t in active]
            d["fixed"] = site_interval(n, net)
    return data


def _html(code, meta, r, trace, run_code, flow):
    mode = ("Private research study" if meta else "Fictional example · no biological interpretation")
    scores = [(NAMES[k], f'{m["auc"]:.5f}', f'{m["points"]:,g}',
               "—" if m["largest"] is None else f'{m["largest"]:,g}')
              for k, m in r["models"].items() if m["auc"] is not None]
    rows = []
    for key, (a,b) in CONTRASTS.items():
        d = r["differences"][key]
        if d["delta"] is None:
            continue
        rows.append((NAMES[a] + " − " + NAMES[b],
                     f'{r["models"][a]["auc"]:.5f}', f'{r["models"][b]["auc"]:.5f}',
                     fmt(d["delta"]), bounds(d["fixed"]), fmt(d["equal"]), bounds(d["omit"])))
    switches = [(NAMES[k], str(c["decisions_changed"]), str(c["pairs_changed"]),
                 str(c["network_pairs"]), str(c["baseline_pairs"])) for k,c in r["choices"].items()]
    sites = []
    for row in trace:
        selected = [NAMES[row[k]] if row["supported"] else "Fallback" for k in POLICIES]
        delta = (row["points_adaptive"] - row["points_anchor"]
                 if row["test_pairs"] and row["supported"] else None)
        sites.append((row["site_key"], row["test_pairs"], *selected,
                      "—" if delta is None else f"{delta:+g}"))
    if not rows:
        findings = "<p>Only fixed models have reportable scores.</p>"
    else:
        effects = table(("Comparison","First","Second","Δ AUROC","95% interval",
                         "Equal sites","Omit one site"),rows,"Paired ranking differences")
        changes = table(("Rule","Changed splits","Changed pairs","Network pairs","Baseline pairs"),
                        switches,"Changes from Adaptive")
        findings = f"""
<p>The first and second AUROCs use the same pairs. A positive change favours the first method.</p>
{effects}<p>{interval_note(r["sites"])}</p>
<h2>How often did each rule differ from Adaptive?</h2>{changes}
<small>Changed splits count all decisions, including sites with no pairs.
Changing a model may leave the rankings unchanged.</small>"""
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Gene Dock V3.7 | {code} | Selection diagnostics</title><style>{CSS}
body{{overflow-wrap:anywhere}} .scroll th:first-child{{position:sticky;left:0;background:#eff8f5;max-width:14em;white-space:normal}}
@media(max-width:520px){{.scroll th:first-child{{position:static}}}}</style></head>
<body><main><header><div><span>GENE DOCK / V3.7</span><span>{code} · {run_code}</span></div>
<h1>How stable were the model choices?</h1><p>{outcome(meta)}</p>
<p class="warning">{mode}. Keep the whole folder private.{support_notice(r)}</p></header>
{flow_panel(flow,meta)}{support_panel(r,trace,"test_pairs")}
<article><h2>What changed?</h2><p>Reference selects from four models. Adaptive can choose any of 13.
Guarded falls back to baseline and Restricted to Reference when the proposed gain does not
survive removing any one inner scoring site under both weightings.</p>{findings}
</article><article><h2>Inspect each held-out site</h2>
<p>Use the site key to match splits.csv with site-flow.csv. The last column counts net points
for Adaptive against the baseline. A dash means no pairs or unsupported selection.</p>
{table(("Site key","Pairs","Reference","Adaptive","Guarded","Restricted","Net points"),sites,"Site decisions")}</article>
<article><h2>Absolute scores</h2><p>Largest-site points are blank if several sites tied for most
pairs or if selection was unsupported at the largest site.</p>
{table(("Model","AUROC","Points","Largest site points"),scores,"Model scores")}</article>
<footer>Read splits.csv for training margins and scores. Check receipt.json against this run.
These retrospective results cannot establish clinical benefit or change defaults.</footer></main></body></html>
"""


def run(code, folder=None):
    profile(code)
    if folder is None:
        study = demo_study(code)
        meta, tag, plan = None, "DEMO", None
    else:
        from ..cohort import graph
        from ..studies.analysis import prepare
        people, hits, meta = read_study(folder, code)
        study = prepare(people, hits, graph())
        plan = forecast(study)
        warn(plan)
        tag = new_code()
    ev = Evaluation(study, tuple(study.sites), np.ones(len(study.y), bool), study.y, study.s)
    trace = []
    with threadpool_limits(limits=1):
        r, _ = evaluate(ev, operators(study.g), trace=trace)
    validate_row(r)
    if plan:
        check(all(plan[k] == r[k] for k in ("pairs","supported_pairs","status")),
              "Preflight and scoring support disagree")
    check(len(trace) == r["decisions"] and sum(t["test_pairs"] for t in trace) == r["pairs"]
          and all(sum(t["points_"+k] or 0 for t in trace) == r["models"][k]["points"] for k in ALL),
          "Split totals disagree")
    flow = site_flow(study,meta)
    attach_keys(flow, trace, splits=True)
    display = _project(r, trace)
    files = tables({code:display})
    files["site-flow.csv"] = flow_csv(flow)
    for row in trace:
        if not row["supported"]:
            for policy in POLICIES:
                row["points_"+policy] = None
    files["splits.csv"] = csv_text([tuple(trace[0]), *(tuple(t.values()) for t in trace)])
    files["index.html"] = _html(code, meta, display, trace, tag, flow)
    files["receipt.json"] = diagnostic_receipt(files, meta, study, "robustness", code, tag)
    return files
