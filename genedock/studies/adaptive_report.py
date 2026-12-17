"""Allowlisted, rounded reports for the optional local adaptive comparison."""

from html import escape
import json

from .. import check
from ..adaptive import ARMS, POLICIES
from ..adaptive.report import RECIPES
from ..adaptive.results import (keys, selection_status, validate_support, validate_scores,
                                validate_choices)
from ..series.report import table
from ..series.results import csv_text
from .adaptive import COMPARISONS
from .catalog import profile

STATUS = {
    "supported": "Both rules had sufficient training support on every scored pair.",
    "partial_fallback": ("Only some pairs supported selection. The totals include the baseline "
                         "fallback on every other pair. Interpret differences cautiously."),
    "fallback_only": ("No scored pair supported model selection. Both rules used the baseline "
                      "on every scored pair. Their comparison is unavailable."),
}
MODELS = ARMS + POLICIES


def _round(n):
    return round(float(n), 3) or 0.0


def projection(obj):
    keys(obj, ("schema", "project", "mode", "status", "models", "differences", "support",
               "choices", "effective"))
    mode, code, state = obj["mode"], obj["project"], obj["status"]
    check(type(code) is str and mode in ("synthetic", "research") and
          type(obj["schema"]) is int and obj["schema"] == 1, "Invalid adaptive result")
    profile(code)
    support = obj["support"]
    validate_support(support)
    check(state == selection_status(support), "Incorrect selection status")
    validate_scores(obj, support["pairs"], external=False, comparisons=COMPARISONS)
    validate_choices(obj["choices"], support, obj["models"])
    omit = POLICIES if state == "fallback_only" else ()
    models = {k: None if k in omit else _round(obj["models"][k]["auc"]) for k in MODELS}
    effects = {}
    for key, (first, second) in COMPARISONS.items():
        d = obj["differences"][key]
        effects[key] = (None if first in omit or second in omit else
                        dict(delta=_round(d["delta"]), equal=_round(d["equal"]),
                             fixed_95=list(map(_round, d["fixed"]))))
    return dict(schema=1, version="3.7", mode=mode, project=code, method="adaptive",
                status=state, models=models, comparisons=effects)


def signed(x):
    return f"{x:+.3f}".replace("-", "−") if x else "0.000"


def summary(data):
    d = data["comparisons"]["primary"]
    if d is None:
        return '<b>Selection unavailable</b>'
    value = d["delta"]
    direction = ("Higher with network choices" if value > 0 else
                 "Lower with network choices" if value < 0 else "No difference at this precision")
    bounds = " to ".join(map(signed, d["fixed_95"]))
    return (f'<span class="value">{signed(value)}</span> <b>{direction}</b>'
            f'<p>95% fixed-score interval {bounds} · Equal-site change {signed(d["equal"])}</p>')


def display(v):
    return "Unavailable" if v is None else f"{v:.3f}"


def effect_row(k, d):
    first, second = COMPARISONS[k]
    label = f"{RECIPES[first]} − {RECIPES[second]}"
    if d is None:
        return (label, "—", "—", "—")
    return (label, signed(d["delta"]), signed(d["equal"]), " to ".join(map(signed, d["fixed_95"])))


CSS = """
*{box-sizing:border-box} body{margin:0;background:#f4f7f6;color:#143741;font:16px/1.55 system-ui,sans-serif}
main{width:min(980px,100%);padding:24px;margin:auto}header{border-top:5px solid #08685e}
header div{display:flex;justify-content:space-between;flex-wrap:wrap;font-weight:700;font-size:.83rem;color:#08685e;margin:15px 0}
h1,h2,p{margin:.5em 0}h1{font:clamp(1.9rem,5vw,3rem)/1.12 Georgia,serif}
h2{font-size:1.26rem;line-height:1.3}small{overflow-wrap:anywhere}
.warning{padding:12px 16px;background:#fcf0df;border-left:4px solid #ad5a1e}
article{background:white;border:1px solid #c8dcd7;border-radius:12px;margin:22px 0;padding:18px}
.value{font-weight:700;display:inline-block;font-size:2rem;color:#006e61;margin-right:12px}
.scroll{overflow:auto;max-width:100%}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}
th,td{padding:8px 12px;text-align:right;border-bottom:1px solid #d7e4e0;font-size:.9rem;white-space:nowrap}
th:first-child{text-align:left}thead{background:#e8f1ef}summary{font-weight:bold;color:#08685e;cursor:pointer}
details{margin:14px 0}footer{color:#456369;font-size:.89rem}small{color:#365860}
@media(max-width:620px){main{padding:15px}article{padding:12px}td,th{padding:7px;font-size:.81rem}
.value{display:block}header div{gap:8px}}@media print{main{padding:0}body{font-size:10pt;background:white}
article{break-inside:avoid;margin:10px 0}.scroll{overflow:visible}th,td{font-size:8pt;padding:4px}}
"""


def page(data):
    code = data["project"]
    title = escape(profile(code)["name"])
    state, scores = data["status"], data["models"]
    demo = data["mode"] == "synthetic"
    intro = ("<b>Synthetic example.</b> All projects use the same 160 fictitious profiles in eight "
             "invented sites. This teaches the method and provides no evidence about this disease."
             if demo else
             "<b>Local research.</b> Match the run code to the private receipt for the endpoint, "
             "labels and exact counts. Review these rounded results before sharing.")
    policies = table(("Selection rule", "Within-site AUROC"),
                     [(RECIPES[k], display(scores[k])) for k in POLICIES], "Selection rules")
    models = table(("Fixed model", "Within-site AUROC"),
                   [(RECIPES[k], display(scores[k])) for k in ARMS], "Fixed models")
    keyset = ("primary", "adaptive_genes", "gene_physical_genes", "graph_path")
    cols = ("Comparison", "Pair-weighted", "Equal sites", "95% interval")
    diffs = data["comparisons"]
    core = table(cols, [effect_row(k, diffs[k]) for k in keyset], "Four key comparisons")
    extra = table(cols, [effect_row(k, diffs[k]) for k in diffs if k not in keyset],
                  "Other paired comparisons")
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Gene Dock V3.7 | {code} | Local adaptive analysis</title><style>{CSS}</style></head>
<body><main><header><div><span>GENE DOCK / V3.7</span><span>{code} · {title}</span></div>
<h1>Does offering network models improve ranking?</h1><p class="warning">{intro}</p></header>
<article><h2>Adaptive minus reference</h2>{summary(data)}
<p><strong>{STATUS[state]}</strong></p>{policies}
<p>The reference chooses among four options without network propagation. The adaptive rule
also considers nine network options. Both select using only training sites before scoring
the held-out site. Either rule can choose the baseline.</p></article>
<article><h2>Which comparison answers your question?</h2>
<p>The first row compares selection rules. The second asks if selection beats simply
using exact rare genes. The last two compare fixed models. Positive changes favour
the first model.</p>{core}
<details><summary>Other comparisons</summary>{extra}</details>
<small>Intervals resample sites with predictions held fixed. Up to six sites use all possible resamples. Larger studies use 10,000 draws after sorting site contributions. Intervals apply to pair-weighted
changes and omit uncertainty from refitting and selection. A dash indicates an unavailable
comparison.</small></article>
<article><h2>All 13 fixed models</h2>
<p>The baseline includes common gene changes and hit counts. Exact genes adds the identities
of rare hits. Physical and dependency refer to the two network layers. Graph averages those
layers. Sharpening reduces the influence of weaker matches.</p>{models}</article>
<footer><p>AUROC is the fraction of points earned across opposite-label pairs within each
site. Ties earn half a point. Equal-site changes give each contributing site the same
weight. Participants may appear in more than one pair. Scores and differences are rounded
separately. A displayed zero can hide a small change.</p>
<p>Exploratory research only. Choosing the highest-scoring fixed model here requires
a new evaluation before making a performance claim.</p></footer></main></body></html>
"""


def render(obj):
    data = projection(obj)
    prefix = (data["project"], data["mode"], data["status"])
    models = [("project", "mode", "selection_status", "model", "within_site_auroc")]
    comparisons = [("project", "mode", "selection_status", "comparison", "first", "second",
                    "delta", "equal_site_delta", "fixed_lo", "fixed_hi")]
    for k, v in data["models"].items():
        models.append((*prefix, k, v))
    for k, d in data["comparisons"].items():
        row = (d["delta"], d["equal"], *d["fixed_95"]) if d else ("",) * 4
        comparisons.append((*prefix, k, *COMPARISONS[k], *row))
    return {"summary.json": json.dumps(data, indent=2, allow_nan=False) + "\n",
            "models.csv": csv_text(models), "comparisons.csv": csv_text(comparisons),
            "index.html": page(data)}
