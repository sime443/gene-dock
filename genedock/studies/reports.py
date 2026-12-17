"""Validate and render the closed, aggregate-only study report."""

from html import escape
import json
from math import isfinite

from .. import ARMS, CONTRASTS, check
from ..tables import csv_text
from .catalog import profile


def _aggregate(summary):
    """Rebuild the allowed fields and normalize signed zeros before serialization."""
    def exact(row, keys):
        check(type(row) is dict and all(type(k) is str for k in row) and set(row) == set(keys),
              "Unexpected study fields")

    def number(x, low=-1):
        check(type(x) in (int, float) and low <= x <= 1 and isfinite(x) and round(x, 3) == x,
              "Expected a finite study metric rounded to three decimals")
        return float(x) if x else 0.0

    exact(summary, ("schema", "project", "mode", "models", "comparisons"))
    check(type(summary["schema"]) is int and summary["schema"] == 1, "Unexpected study schema")
    project, mode = summary["project"], summary["mode"]
    check(type(project) is str, "Expected a project code")
    title = profile(project)["name"]
    check(type(mode) is str and mode in ("synthetic", "research"), "Unexpected study mode")
    exact(summary["models"], ARMS)
    exact(summary["comparisons"], CONTRASTS)
    models = {k: number(summary["models"][k], 0) for k in ARMS}
    pairs = {}
    for key, (a, b) in CONTRASTS.items():
        row = summary["comparisons"][key]
        exact(row, ("delta", "fixed_95"))
        delta = number(row["delta"])
        # The two scores and their difference each round independently.
        check(abs(delta - (models[a] - models[b])) < 0.0015, "Inconsistent AUROC difference")
        limits = row["fixed_95"]
        check(type(limits) is list and len(limits) == 2, "Expected two interval limits")
        lo, hi = map(number, limits)
        check(lo <= hi, "Reversed interval limits")
        pairs[key] = {"delta": delta, "fixed_95": [lo, hi]}
    return title, {"schema": 1, "project": project, "mode": mode,
                   "models": models, "comparisons": pairs}


def render(summary):
    """Return all four study files as deterministic, newline-terminated text."""
    title, data = _aggregate(summary)
    prefix = [data["project"], data["mode"]]
    models = [["project", "mode", "model", "within_site_auroc"]]
    for k, value in data["models"].items():
        models.append([*prefix, k, f"{value:.3f}"])
    pairs = [["project", "mode", "comparison", "first", "second", "delta", "fixed_low", "fixed_high"]]
    for key, (a, b) in CONTRASTS.items():
        row = data["comparisons"][key]
        values = [row["delta"], *row["fixed_95"]]
        pairs.append([*prefix, key, a, b, *(f"{v:.3f}" for v in values)])
    return {
        "summary.json": json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n",
        "models.csv": csv_text(models),
        "comparisons.csv": csv_text(pairs),
        "index.html": _page(title, data),
    }


_FEATURES = {
    "anchor": "Common hits and counts of common, rare and unresolved hits.",
    "direct": "Adds similarity in rare genes and their pathways to the anchor.",
    "graph": "Adds similarity in network projections of rare hits to the anchor.",
    "diagonal": "Adds only each profile’s rare self-similarity to the anchor.",
}


def _plot(pairs):
    def signed(v):
        return f"{v:+.3f}".replace("-", "−") if v else "0.000"

    # Use one symmetric scale. A percentile interval can exclude its point estimate.
    extent = max(abs(x) for row in pairs.values() for x in (row["delta"], *row["fixed_95"]))
    scales = (.002, .005, .01, .02, .03, .05, .075, .1, .15, .2, .3, .5, .75, 1)
    bound = next(x for x in scales if x >= extent)

    def position(x):
        return f"{50 + 50 * x / bound:.4f}%"

    rows = []
    for key, (a, b) in CONTRASTS.items():
        delta = pairs[key]["delta"]
        lo, hi = pairs[key]["fixed_95"]
        rows.append(f"""<div class="row">
<dt>{a.capitalize()} vs {b}</dt>
<dd class="track" aria-hidden="true">
<span class="range" style="left:{position(lo)};right:{position(-hi)}"></span>
<span class="dot" style="left:{position(delta)}"></span></dd>
<dd class="delta"><span class="sr">Difference </span>{signed(delta)}</dd>
<dd class="limits"><span class="sr">95% interval </span>[{signed(lo)}, {signed(hi)}]</dd>
</div>""")
    return f"""<div class="row headings" aria-hidden="true">
<span>Comparison</span><span class="axis"><span>{signed(-bound)}</span>
<span>0</span><span>{signed(bound)}</span></span>
<span>Difference</span><span>95% interval</span></div>
<dl>{''.join(rows)}</dl>"""


_STYLE = """
*{box-sizing:border-box}
body{margin:0;color:#16343e;background:#f5f7f5;font:16px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Arial,sans-serif}
main{max-width:1040px;margin:auto;padding:38px clamp(16px,5vw,56px)}
header{border-top:5px solid #05746c}
.brand{display:flex;justify-content:space-between;gap:.5rem 1rem;flex-wrap:wrap;
color:#08685f;margin-top:16px;font-size:.88rem;font-weight:600}
.brand b{letter-spacing:.12em}
h1,h2{letter-spacing:-.025em;line-height:1.12}
h1{font:normal clamp(2.1rem,5vw,3.5rem)/1.08 Georgia,serif;margin:.45em 0}
h2{font-size:1.32rem;margin:1.5em 0 .45em}
p{margin:.55em 0 1em;max-width:85ch}
.notice{background:#e2f1ed;color:#164c48;border-left:4px solid #05746c;
padding:.8rem 1rem;max-width:none}
.synthetic{background:#fff0d4;color:#694006;border-color:#a56700}
dl,dd,figure{margin:0;font-variant-numeric:tabular-nums}
.scores,figure{background:white;border:1px solid #cddedb}
.scores{display:grid;grid-template-columns:repeat(4,1fr);background:#cddedb;gap:1px}
.scores div{padding:1em;background:white}
dt{font-weight:650}
.scores dd,figcaption,footer,.headings{font-size:.9rem;color:#435e67}
.scores strong{display:block;font-size:1.85rem;color:#08685f;font-weight:550;margin-bottom:.2em}
figure{padding:.5rem 1.2rem 1rem}
.row{display:grid;grid-template-columns:9rem 1fr 5.5rem 9.5rem;gap:1rem;align-items:center;
padding:.75rem 0;border-bottom:1px solid #dae5e3;font-size:.94rem;text-align:right}
.row dt,.headings>span:first-child{text-align:left}
.headings{font-size:.84rem;font-weight:600}
.axis,.track{position:relative;margin:0 1.6rem}
.axis{display:flex;justify-content:space-between}
.axis span:first-child{transform:translateX(-50%)}.axis span:last-child{transform:translateX(50%)}
.axis span:nth-child(2){position:absolute;left:50%;transform:translateX(-50%)}
.track{height:22px;background:#f2f7f6;border-inline:1px solid #bdcfcc}
.track:before{content:"";position:absolute;inset:0 auto 0 50%;border-left:1px dashed #506c72}
.range,.dot{position:absolute;top:50%;background:#05746c}
.range{height:3px;transform:translateY(-50%)}
.range:before,.range:after{content:"";position:absolute;top:-4px;height:11px;
border-left:2px solid #05746c}
.range:before{left:-1px}.range:after{right:-1px}
.dot{width:12px;height:12px;transform:translate(-50%,-50%);border-radius:50%;background:#153847}
.delta{font-weight:700}
.sr{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap}
figcaption{padding-top:1rem}
footer{margin-top:1.5rem;border-top:1px solid #b9cfca;padding-top:.6rem}
@media screen and (max-width:780px){
main{padding-top:20px}.scores{grid-template-columns:repeat(2,1fr)}
.row{grid-template-columns:1fr auto auto;gap:.5em .9em}
.track,.axis{grid-row:2;grid-column:1/-1}
.headings>span:not(.axis){display:none}.axis{grid-row:1}
}
@media screen and (max-width:440px){
figure,.scores div{padding:.75rem}.row{grid-template-columns:1fr auto}
.limits{grid-row:2;grid-column:1/-1;text-align:left;color:#435e67;font-size:.88rem}
.limits .sr{position:static;clip-path:none}.track{grid-row:3}
}
@media print{
*{print-color-adjust:exact}html{font-size:10pt}body{background:white;font-size:10pt}
main{padding:0}h1{font-size:25pt}h2{break-after:avoid}
.scores,figure{break-inside:avoid}.row{padding:.5em 0}
}
"""


def _page(title, data):
    project, mode = data["project"], data["mode"]
    if mode == "synthetic":
        status = "Simulated data"
        note = "Every project uses the same synthetic example. These scores tell us nothing about this cancer."
    else:
        status = "Exploratory research"
        note = "These results from a local retrospective analysis still need independent validation."
    cards = "".join(f"""<div><dt>{k.capitalize()}</dt>
<dd><strong>{value:.3f}</strong>{_FEATURES[k]}</dd></div>""" for k, value in data["models"].items())
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>Gene Dock | {escape(project)} | {status}</title><style>{_STYLE}</style></head>
<body><main><header>
<div class="brand"><b>GENE DOCK</b><span>{escape(project)} · {escape(title)}</span></div>
<h1>Do rare hits improve ranking?</h1>
<p class="notice {mode}"><strong>{status}.</strong> {note}</p></header>
<h2>Within-site AUROC</h2>
<p>We evaluate only profiles with both common and rare mapped hits. Each site is held out
in turn. Within that site, we compare every pair with opposite labels. Ranking label 1
above label 0 earns one point. Ties earn half a point. AUROC is the average across all pairs.</p>
<dl class="scores">{cards}</dl>
<h2>Paired differences in AUROC</h2>
<p>All models use the same pairs. Each dot shows the first model’s AUROC minus the second’s.
Positive differences favor the first model.</p>
<figure>{_plot(data["comparisons"])}
<figcaption>Lines show 95% intervals from resampling sites with predictions held fixed.
Up to six sites use all possible resamples. Larger studies use 10,000 draws after sorting site contributions. These intervals exclude uncertainty from refitting. Scores and differences are rounded separately
to three decimals. A displayed zero can hide a small difference.</figcaption></figure>
<footer>For research only. These rankings have no established clinical use.</footer>
</main></body></html>
"""
