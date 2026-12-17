"""Private local site reports. The V3.6 public aggregate format remains frozen."""

import numpy as np
from threadpoolctl import threadpool_limits

from .. import check
from ..diagnostics.folds import Evaluation
from ..robustness import POLICIES
from ..series.analysis import number, operators
from ..series.report import table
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
from . import ALL, BANDS, CLINICAL, COMPARISONS, METRICS
from .analysis import internal, Population
from .report import label, METRIC, ORDER, signed
from .results import DIFF, mix_limit, tables, validate_row


def _compare(r, trace):
    """Local display projection. Never single out an arbitrary tied site."""
    top = [row for row in trace if row["pairs"] == r["largest_pairs"]]
    results = {}
    for k, (first, second) in COMPARISONS.items():
        selector = first in POLICIES
        available = not selector or bool(r["supported_pairs"])
        counts = [row["pairs"] for row in trace]
        net = [row["net_" + k] for row in trace]
        d = dict(r["contrasts"][k]) if available else dict.fromkeys(DIFF)
        interval = site_interval(counts, net) if available else [None, None]
        d.update(fixed_low=interval[0], fixed_high=interval[1], largest_sites=len(top),
                 abs_composition_bound=mix_limit(r) if available else None)
        observed = [row[k] for row in top if row["supported"] or not selector]
        d.update(largest_low=min(observed, default=None), largest_high=max(observed, default=None),
                 largest_available=len(observed))
        if len(top) != 1:
            d.update(largest=None, rest=None)
        elif selector:
            if not top[0]["supported"]:
                d["largest"] = None
            if r["supported_pairs"] == top[0]["pairs"] * top[0]["supported"]:
                d["rest"] = None
        if d["largest"] is None or d["rest"] is None:
            d.update(composition=None, within=None, abs_composition_bound=None)
        results[k] = d
    return results


def _export(code, r, trace, flow, effects, scores, support):
    files = tables({code: r})
    files["site-flow.csv"] = flow_csv(flow)
    files["scores.csv"] = csv_text([
        ("study", "status", "model", "pairs", "points", "auroc"),
        *((code, r["status"], k, r["pairs"], pts, auc) for k,(pts,auc) in scores.items())])
    fields = (*DIFF, "abs_composition_bound", "fixed_low", "fixed_high", "largest_sites",
              "largest_low", "largest_high", "largest_available")
    files["contrasts.csv"] = csv_text([
        ("study", "status", "first", "second", *fields),
        *((code, r["status"], *COMPARISONS[k], *(d[f] for f in fields)) for k,d in effects.items())])
    groups = [("study","status","band","pairs","method","points","auroc","supported_pairs")]
    for key in BANDS:
        group, available = r["strata"][key], support[key]
        n = group["pairs"]
        for name in ALL:
            pts = group["points"][name] if available or name not in POLICIES else None
            groups.append((code,r["status"],key,n,name,pts,
                           number(pts/n) if n and pts is not None else None,available))
    files["overlap.csv"] = csv_text(groups)
    # A fallback prediction contributes to overall scores where some pairs support
    # selection. It does not constitute a model comparison for that one site.
    rows = []
    for t in trace:
        row = dict(t)
        if not row["supported"]:
            for k,(a,_) in COMPARISONS.items():
                if a in POLICIES:
                    row[k] = row["net_"+k] = None
        rows.append(row)
    files["sites.csv"] = csv_text([tuple(rows[0]), *(tuple(row.values()) for row in rows)])
    return files


def _range(lo, hi):
    return "—" if lo is None else signed(lo) + " to " + signed(hi)


def _page(code, meta, r, trace, tag, flow, effects, scores, support):
    warning = "Private study" if meta else "Fictional demonstration · no biological inference"
    estimates, correlations, group_scores, influence = [], [], [], []
    tied = next(iter(effects.values()))["largest_sites"] > 1
    for name in ORDER:
        u, v = COMPARISONS[name]
        d = effects[name]
        if d["delta"] is None:
            continue
        estimates.append([label(name), f"{scores[u][1]:.5f}", f"{scores[v][1]:.5f}",
                          signed(d["delta"]), _range(d["fixed_low"], d["fixed_high"]),
                          signed(d["equal"])])
        if tied:
            impact = [_range(d["largest_low"], d["largest_high"]),
                      f'{d["largest_available"]} / {d["largest_sites"]}']
        else:
            impact = [signed(d["largest"]), signed(d["rest"])]
        influence.append([label(name), *impact, _range(d["low"], d["high"])])
        for field in METRICS:
            if field in CLINICAL:
                continue
            t = r["associations"][name][field]
            correlations.append([label(name), METRIC[field], t["n"],
                                 *[signed(t[k]) for k in ("rho","low","high")], t["omissions"]])
        groups = []
        for key in BANDS:
            part = r["strata"][key]
            available = part["pairs"] and (support[key] or u not in POLICIES)
            groups.append(signed((part["points"][u] - part["points"][v])/part["pairs"])
                          if available else "—")
        group_scores.append([label(name), *groups])
    impact_head = ["Tied range", "Available"] if tied else ["Largest site", "Other sites"]
    note = ("The range covers the available site effects among sites tied for the most pairs. "
            "No unique largest-versus-rest breakdown exists." if tied else
            "The largest site supplied the most pairs. Other sites are pooled by pair count.")
    site_rows = []
    for row in trace:
        site_rows.append([row["site_key"], row["people"], row["pairs"],
                          f'{row["test_median_hits"]:g}', f'{row["test_unmapped"]:.1%}',
                          f'{row["test_positive"]:.1%}',
                          signed(row["adaptive_anchor"]) if row["supported"] else "Fallback"])
    counts = [f'{k.title()} ({r["strata"][k]["pairs"]:,})' for k in BANDS]
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; form-action 'none'; base-uri 'none'">
<title>Gene Dock V3.7 | Site differences | {code}</title><style>{CSS}
body{{overflow-wrap:anywhere}}.scroll th:first-child{{position:sticky;left:0;background:#eff8f5;max-width:14em;white-space:normal}}
@media(max-width:520px){{.scroll th:first-child{{position:static}}}}</style></head>
<body><main><header><div><span>GENE DOCK / V3.7</span><span>{code} · {tag}</span></div>
<h1>Site differences</h1><p>{outcome(meta)}</p><p class="warning">{warning}. Keep every file in this folder private.{support_notice(r)}</p></header>
{flow_panel(flow,meta)}{support_panel(r,trace,"pairs")}
<article><h2>Where did the rankings change?</h2>
<p>Compare the first and second AUROC on the same pairs. Positive changes favour the first method.
Adaptive chooses among 13 models and Reference among four. The baseline uses common changes
and hit counts. A dash marks an unavailable result.</p>
{table(["Comparison","First","Second","Change","95% interval","Equal sites"],estimates,"Ranking changes")}
<p>{interval_note(r["sites"])}</p>
<h2>How much did a site matter?</h2>
<p>{note}</p>
{table(["Comparison",*impact_head,"Omit one site"],influence,"Site influence")}
</article><article><h2>Compare the scoring sites</h2>
<p>Use the site key to match sites.csv with site-flow.csv. The last column compares Adaptive against baseline.</p>
{table(["Site key","People scored","Pairs","Median genes","Unmapped","Positive","Change"],site_rows,"Site totals")}
<p>Median genes, the unmapped share and label mix describe eligible records at each scoring site.
Pre-selection losses, age and gender are unknown. Gene counts do not measure sequencing depth.</p></article>
<article><h2>How did differences relate to performance?</h2>
<p>Negative rank correlations mean larger absolute differences from the training set went with smaller
relative gains. Low and high show the range after leaving one site out at a time. The final column
counts defined omissions. Estimates require five sites with complete values and variation.
Sites where the selectors agree contribute a zero difference.</p>
{table(["Comparison","Measure","Sites","Rank correlation","Low","High","Omissions"],correlations,"Associations")}</article>
<article><h2>Did the training set include the rare genes?</h2>
<p>In {r["any_shared_pairs"]:,} pairs both people had at least one rare gene represented in training.
Below, a person meets the stricter exploratory test when at least half of their mapped rare genes
were seen in training. Columns count how many people per pair met that test.</p>
{table(["Change in AUROC",*counts],group_scores,"Overlap bands")}
<p>Small groups can produce unstable estimates. Check supported pairs by group in overlap.csv.</p></article>
<footer>Check receipt.json for input and output hashes. These findings are descriptive, with no established clinical use.</footer></main></body></html>
"""


def run(code, folder=None):
    profile(code)
    if folder is None:
        study = demo_study(code)
        meta, tag, plan = None, "DEMO", None
    else:
        from ..cohort import graph
        from ..studies.analysis import prepare
        people,hits,meta = read_study(folder,code)
        study = prepare(people,hits,graph())
        plan = forecast(study)
        warn(plan)
        tag = new_code()
    ev = Evaluation(study,tuple(study.sites),np.ones(len(study.y),bool),study.y,study.s)
    trace = []
    with threadpool_limits(limits=1):
        r,_ = internal(ev,operators(study.g),Population(study.c,None),trace=trace)
    validate_row(r)
    if plan:
        check(all(plan[k] == r[k] for k in ("pairs","supported_pairs","status")),
              "Preflight and scoring support disagree")
    check(len(trace)==r["sites"] and sum(t["pairs"] for t in trace)==r["pairs"],
          "Local scoring totals disagree")
    flow = site_flow(study,meta)
    attach_keys(flow,trace,splits=False)
    effects = _compare(r,trace)
    scores = {}
    for k in ALL:
        pts = sum(x["points"][k] for x in r["strata"].values())
        scores[k] = ((pts, number(pts/r["pairs"])) if r["supported_pairs"] or k not in POLICIES
                     else (None,None))
    support = {k:sum(row[k+"_pairs"] for row in trace if row["supported"]) for k in BANDS}
    check(sum(support.values()) == r["supported_pairs"], "Missing overlap support")
    files = _export(code, r, trace, flow, effects, scores, support)
    files["index.html"] = _page(code, meta, r, trace, tag, flow, effects, scores, support)
    files["receipt.json"] = diagnostic_receipt(files, meta, study, "shift", code, tag)
    return files
