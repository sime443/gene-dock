"""Generate deterministic CSV tables and a standalone HTML report."""

import csv
from html import escape
from io import StringIO
import json

from .reporting import (CHALLENGERS, COMPARISONS, CONTRASTS, MODELS, SHUFFLES, VARIANTS,
                        WEIGHTS, passes, validate)


def csv_text(rows):
    output = StringIO()
    csv.writer(output, lineterminator="\n").writerows(rows)
    return output.getvalue()


def render(data):
    validate(data)
    models = [["model", "points", "within_site_auroc", "equal_site_auroc", "average_precision"]]
    for key in MODELS:
        m = data["models"][key]
        models.append([key, m["points"], m["auc"], m["equal_site"], m["ap"]])
    contrasts = [["comparison", "first", "second", "delta", "fixed_low", "fixed_high",
                  "refit_low", "refit_high"]]
    for key, (a, b) in COMPARISONS.items():
        r = data["comparisons"][key]
        contrasts.append([key, a, b, r["delta"], *r["fixed_95"],
                          *data["refit"].get(key, ("", ""))])
    weights = [["weight", "anchor", "direct", "delta", "fixed_low", "fixed_high"]]
    for key in WEIGHTS:
        r = data["weights"][key]
        weights.append([key, r["anchor"], r["direct"], r["delta"], *r["fixed_95"]])
    variants = [["setting", *CONTRASTS]]
    for k in VARIANTS:
        variants.append([k, *(data["sensitivity"][k][v] for v in CONTRASTS)])
    shuffle = [["within_site_block", *CHALLENGERS]]
    for k in SHUFFLES:
        shuffle.append([k, *(data["reassignment"][k][v] for v in CHALLENGERS)])
    return {
        "summary.json": json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n",
        "models.csv": csv_text(models),
        "comparisons.csv": csv_text(contrasts),
        "weights.csv": csv_text(weights),
        "sensitivity.csv": csv_text(variants),
        "reassignment.csv": csv_text(shuffle),
        "index.html": page(data),
    }


STYLE = """
*{box-sizing:border-box}body{margin:0;color:#16323d;background:#f4f6f4;font:16px/1.55 system-ui,sans-serif}
main{max-width:940px;margin:auto;padding:44px 5%}header{border-top:5px solid #02736b}
small{display:block;margin:19px 0;color:#086b63;font-weight:700;letter-spacing:.1em}
h1,h2{line-height:1.15;letter-spacing:-.025em}h1{font:normal clamp(2.1rem,5vw,3.5rem)/1.05 Georgia,serif}
h2{margin-top:2em;font-size:1.25rem}p{max-width:78ch}.intro{font-size:1.12rem}
figure{margin:20px 0;background:white;padding:20px;border:1px solid #d4e2df}
.line{position:relative;height:28px;margin:4px 5px 14px;background:#f3f7f7}
.line:before{position:absolute;content:"";left:50%;height:100%;border-left:1px dashed #425d62}
.bar,.point{position:absolute;top:13px;height:3px;background:#00776e}
.point{height:13px;width:13px;top:8px;border-radius:50%;transform:translateX(-50%);background:#183744}
.axis{display:flex;justify-content:space-between;font-size:.85rem}.wrap{overflow-x:auto}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:.92rem}
td,th{text-align:right;padding:.52em .7em;border-bottom:1px solid #cad9d6;white-space:nowrap}
thead{background:#193e48;color:white}th:first-child{text-align:left}tbody th{font-weight:500}
figcaption,footer{color:#4f616a;font-size:.92rem}footer{margin-top:40px;border-top:1px solid #96b0af}
@media print{body{background:white;font-size:10pt}main{padding:0}h2{break-after:avoid}
figure,tr{break-inside:avoid}*{print-color-adjust:exact}table{font-size:9pt}}
"""


def table(headers, rows):
    head = "".join(f'<th scope="col">{escape(v)}</th>' for v in headers)
    body = []
    for title, *fields in rows:
        cells = "".join(f"<td>{escape(str(v))}</td>" for v in fields)
        body.append(f'<tr><th scope="row">{escape(title)}</th>{cells}</tr>')
    return ('<div class="wrap"><table><thead><tr>' + head + "</tr></thead><tbody>"
            + "".join(body) + "</tbody></table></div>")


def page(d):
    def position(x):
        return 50 + x * 2000

    def label(k):
        return k.replace("_", " ").capitalize()

    s = d["sample"]
    plots = []
    for k in ("direct_added", "graph_added", "graph_vs_direct", "unscaled_rare"):
        a, b = COMPARISONS[k]
        lo, hi = d["refit"][k]
        gain = d["comparisons"][k]["delta"]
        plots.append(f"""<b>{label(a)} vs {b}</b> &nbsp; {gain:+.5f} &nbsp; [{lo:+.5f}, {hi:+.5f}]
<div class="line" aria-hidden="true">
<span class="bar" style="left:{position(lo):.3f}%;width:{(hi-lo)*2000:.3f}%"></span>
<span class="point" style="left:{position(gain):.3f}%"></span></div>""")
    rows = []
    for k in MODELS:
        v = d["models"][k]
        rows.append([label(k), f'{v["points"]:g}', f'{v["auc"]:.5f}',
                     f'{v["equal_site"]:.3f}', f'{v["ap"]:.3f}'])
    score_table = table(["Model", "Points", "AUROC", "Equal site", "AP"], rows)
    rows = []
    for k in WEIGHTS:
        v = d["weights"][k]
        lo, hi = v["fixed_95"]
        rows.append([label(k), f'{v["anchor"]:.5f}', f'{v["direct"]:.5f}',
                     f'{v["delta"]:+.5f}', f"{lo:+.5f} to {hi:+.5f}"])
    weight_table = table(["Weight", "Baseline", "Direct", "Change", "Fixed 95% interval"], rows)
    status = " · ".join(label(k) + (" passed" if passes(d, k) else " did not pass")
                        for k in CHALLENGERS)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>Gene Dock | Rare features and recorded ER status</title><style>{STYLE}</style></head>
<body><main><header><small>GENE DOCK &nbsp; / &nbsp; TCGA-BRCA &nbsp; / &nbsp; DEVELOPMENT STUDY</small>
<h1>Do rare gene hits improve ranking?</h1>
<p class="intro">The anchor combines common hits and three counts. Direct adds rare gene and
pathway similarities. Graph adds propagated rare similarities. Higher scores indicate
recorded ER-negative status.</p>
<p>Research screen &nbsp; / &nbsp; <b>{status}</b></p></header>
<p>Of {s['people']} mixed profiles, {s['paired_people']} contributed to
{s['pairs']:,} opposite-class pairs within {s['informative_sites']} informative sites.</p>
<h2>Change in within-site AUROC</h2>
<figure>{''.join(plots)}
<div class="axis"><span>−0.025</span><span>0</span><span>+0.025</span></div>
<figcaption>Dots show the first model minus the second. Lines show approximate 95% intervals
after deleting each site and refitting. The last comparison removes count adjustment and is
exploratory. Positive values favor the first model.</figcaption></figure>
<h2>Rankings on the same profiles</h2>
<p>Each correct ordering earns one point. Ties earn half. AUROC weights each pair equally.
Equal site gives each informative site the same weight. AP is average precision.</p>
{score_table}
<h2>Exploratory count weights</h2>
<p>One is the primary weight. Zero omits count adjustment. The intervals here resample
sites with predictions fixed, so they exclude refitting uncertainty.</p>
{weight_table}
<footer><p>These are development results. They have no established clinical use.
See the methods and source credits included with the software.</p></footer>
</main></body></html>
"""
