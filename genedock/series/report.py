"""Build one offline, script-free report from the checked release aggregates."""

from .. import ARMS, check
from . import PROJECTS, TRANSFER

LABEL = {"LUAD": "Lung", "COAD": "Colon", "PRAD": "Prostate", "OV": "Ovary",
         "PAAD": "Pancreas", "READ": "Rectum", TRANSFER: "Colon → rectum"}
TESTS = ("LUAD", "COAD", "PRAD", "OV", "PAAD", TRANSFER)
QUESTION = {
    "LUAD": "Lung adenocarcinoma · pathological N1–3 vs N0",
    "COAD": "Colon adenocarcinoma · pathological N1–3 vs N0",
    "PRAD": "Prostate adenocarcinoma · Gleason pattern sum 8–10 vs 4–7",
    "OV": "Serous ovarian cancers · FIGO stage IV vs I–III",
    "PAAD": "Pancreatic ductal subset · pathological N1–3 vs N0",
    TRANSFER: "Fit on colon cases, score rectal cases · pathological N1–3 vs N0",
}
TITLES = {"direct_added": "Direct − baseline", "graph_added": "Graph − baseline",
          "graph_vs_direct": "Graph − direct", "direct_vs_diag": "Direct − diagonal",
          "graph_vs_diag": "Graph − diagonal"}


def fmt(n):
    return f"{n:+.4f}".replace("-", "−")


def bounds(x):
    return " to ".join(map(fmt, x)) if x else "Unavailable"


def table(header, rows, label):
    titles = "".join(f'<th scope="col">{x}</th>' for x in header)
    body = "".join('<tr><th scope="row">' + row[0] + '</th>' +
                   "".join(f"<td>{x}</td>" for x in row[1:]) + "</tr>" for row in rows)
    return (f'<div class="scroll" role="region" tabindex="0" aria-label="{label}">'
            f'<table aria-label="{label}"><thead><tr>{titles}</tr></thead>'
            f'<tbody>{body}</tbody></table></div>')


def chart(data, key, i):
    def position(v):
        return 50 + 250 * v

    rows = []
    for code in TESTS:
        x = data[code]["result"]["comparisons"][key]
        lo, hi = x["fixed_95"]
        check(-.2 <= lo <= x["delta"] <= hi <= .2, "Plot range exceeded")
        special = ' transfer' if code == TRANSFER else ''
        rows.append(f"""<div class="plot{special}">
          <strong>{LABEL[code]}</strong>
          <div class="track" aria-hidden="true"><span style="left:{position(lo):.4f}%;width:{(hi-lo)*250:.4f}%"></span>
          <i style="left:{position(x['delta']):.4f}%"></i></div>
          <div class="value"><b>{fmt(x['delta'])}</b><small>{bounds(x['fixed_95'])}</small></div>
        </div>""")
    return f"""<div class="view v{i}"><h3>{TITLES[key]} · change in AUROC</h3>
      <div class="plot labels"><span>Study</span><div class="ticks"><span>−0.20</span>
      <span>−0.10</span><span>0</span><span>+0.10</span><span>+0.20</span></div>
      <span>Estimate &amp; 95% interval</span></div>{''.join(rows)}</div>"""


def detail(data, code):
    entry = data[code]
    r, f = entry["result"], entry["flow"]
    s = r["sample"]
    a = r["valid_deletions"]
    if code == TRANSFER:
        note = ("The training set contains 426 colon cases. No participant or tissue source "
                "code overlaps between the two projects. All 149 rectal cases were held back "
                "during training. Only fixed-prediction intervals apply here.")
    elif a < f["sites"]:
        note = (f"Only {a} of {f['sites']} site deletions retained enough data. "
                "A complete refit interval is unavailable. The smallest original training "
                f"set had {f['smallest_training']} eligible people.")
    else:
        note = f"All {a} site deletions met the criteria for refitting."
    rows = []
    for key, item in r["comparisons"].items():
        rows.append([TITLES[key], fmt(item["delta"]), bounds(item["refit_95"]),
                     bounds(item["fixed_95"]), fmt(item["equal"]), bounds(item["omitted"])])
    fields = ["Comparison", "Change", "Refit 95%", "Fixed 95%", "Equal sites", "Omit one site"]
    return f"""<details><summary>{QUESTION[code]}</summary><div class="inside">
      <p>{s['paired_people']} people formed {s['pairs']:,} opposite-label pairs at
      {s['informative_sites']} sites. The largest site contributed {s['maximum_share']:.1%}
      of the pairs. The effective site count was {s['effective_sites']:.2f}.</p>
      {table(fields,rows,LABEL[code]+' estimates')}<p>{note}</p></div></details>"""


CSS = """
*{box-sizing:border-box}body{margin:0;background:#f3f5f4;color:#18353c;font:16px/1.52 system-ui,sans-serif}
main,header div,footer div{max-width:1110px;margin:auto;padding:0 28px}
header{background:#102f38;color:#fff;padding:26px 0 43px;border-bottom:5px solid #57c9b0}
.brand{display:flex;align-items:center;justify-content:space-between;letter-spacing:.11em;text-transform:uppercase;font-size:.8rem;font-weight:700;color:#9fe5d6}
h1,h2,h3,p{margin:0}h1,h2{letter-spacing:-.038em;line-height:1.12}
h1{font-size:clamp(2rem,5vw,3.4rem);margin:35px 0 16px;max-width:900px}header p{color:#ddecf0;max-width:825px;font-size:1.1rem}
h2{font-size:clamp(1.45rem,3vw,1.95rem);margin:0 0 14px}h3{font-size:1.02rem;margin:20px 0 7px}
p+p{margin-top:13px}p{max-width:92ch}section{margin:32px 0}small{display:block;font-size:.8rem;color:#48636c}
.finding{border-left:4px solid #07786d;padding:4px 20px}.tag{font-weight:700;letter-spacing:.12em;color:#00675c;text-transform:uppercase;font-size:.76rem;margin:0 0 10px}
.card,details{background:white;border:1px solid #d6e0de;border-radius:12px}
.card{padding:24px 27px}details{margin-bottom:9px}summary{padding:17px;cursor:pointer;font-weight:650}
details[open] summary{color:#00665b}.inside{padding:0 17px 18px}summary:hover{text-decoration:underline}
.scroll{max-width:100%;overflow:auto;margin:16px 0}table{font-size:.88rem;border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
td,th{padding:11px 10px;border-bottom:1px solid #dce5e4;white-space:nowrap;text-align:right}
th:first-child{text-align:left}thead{background:#eaf0ef}thead th{color:#39575e}
tbody tr:hover{background:#f3f8f7}tbody tr:last-child{border-top:2px solid #a5bfbd}
input{position:absolute;opacity:0}label{display:inline-block;color:#173c46;font-weight:650;font-size:.88rem;border:1px solid #a9c0bf;border-radius:20px;margin:16px 6px 0 0;cursor:pointer;padding:7px 12px}
input:checked+label{background:#125d59;color:white;border-color:#125d59}input:focus-visible+label{outline:3px solid #e89933}
.view{display:none}#c0:checked~.v0,#c1:checked~.v1,#c2:checked~.v2{display:block}
.plot{display:grid;grid-template-columns:152px 1fr 180px;gap:24px;align-items:center;padding:9px 0;border-top:1px solid #e1e8e6;font-variant-numeric:tabular-nums}
.plot strong{font-size:.95rem}.value,.labels>span:last-child{text-align:right}.value b{font-size:1.05rem}
.ticks{display:flex;justify-content:space-between;font-size:.75rem;position:relative;height:20px}
.ticks span{position:absolute;transform:translateX(-50%)}.ticks span:nth-child(2){left:25%}.ticks span:nth-child(3){left:50%}.ticks span:nth-child(4){left:75%}.ticks span:nth-child(5){left:100%}
.labels{color:#50666b;font-size:.8rem;border:0}.track{position:relative;background:linear-gradient(to right,#dce6e4 1px,transparent 1px) 0 0/25% 100%;height:44px;border-right:1px solid #dce6e4}
.track:before{content:"";position:absolute;left:50%;height:100%;border-left:1px dashed #506c72}
.track span,.track i{position:absolute;top:50%;background:#00796b}.track span{height:3px;transform:translateY(-50%)}
.track i{height:13px;width:13px;border-radius:50%;transform:translate(-50%,-50%);box-shadow:0 0 0 1.5px white}
.transfer{border-top:2px solid #a5bfbd}.transfer .track span,.transfer .track i{background:#944417}
.note{color:#405b64;font-size:.91rem}.hint{font-size:.9rem;margin:14px 0 0;color:#435f68}
footer{background:#deebe8;font-size:.86rem;padding:26px 0;color:#36545a}
@media(max-width:740px){
main,header div,footer div{padding:0 14px}.card{padding:18px 13px}body{font-size:15px}
.brand{font-size:.69rem}label{font-size:.79rem;padding:6px 9px;margin:10px 4px 0 0}
.plot{grid-template-columns:1fr auto;gap:1px 4px;padding:10px 0}.track,.ticks{grid-column:1/-1;grid-row:2;margin:0 20px;height:30px}
.value small{font-size:.76rem}.labels>span{display:none}.labels{padding:4px 0 0}.ticks{height:20px}
.plot strong{font-size:.86rem}.inside{padding:0 12px 15px}summary{padding:13px}
}
@media print{body{background:white;color:black;font-size:10pt}header{background:white;color:black;padding:7px 0}header p,.brand{color:black}input,label{display:none}
.view{display:block!important;break-inside:avoid}.scroll{overflow:visible}table{font-size:8pt}td,th{padding:5px}details{break-inside:avoid}
details::details-content{content-visibility:visible}.track i,.track span{print-color-adjust:exact}}
"""


def html(data):
    total = sum(data[k]["flow"]["eligible"] for k in PROJECTS)
    choices = tuple(TITLES)[:3]
    buttons = "".join(f'<input type="radio" id="c{i}" name="contrast" '
                      + ('checked' if i == 0 else '') + f'><label for="c{i}">{TITLES[k]}</label>'
                      for i, k in enumerate(choices))
    plots = "".join(chart(data, key, i) for i, key in enumerate(choices))
    ranks, flow = [], []
    for code in TESTS:
        r = data[code]["result"]
        s = r["sample"]
        ranks.append([LABEL[code], *[f'{r["models"][arm]["auc"]:.4f}' for arm in ARMS],
                      str(s["paired_people"]), f'{s["pairs"]:,}', f'{s["maximum_share"]:.1%}'])
    for code in PROJECTS:
        f, r = data[code]["flow"], data[code]["result"]
        flow.append([code, str(f["primary"]), str(f["allowed"]), str(f["known"]),
                     str(f["eligible"]), str(f["positive"]), str(f["mapped"]),
                     str(f["smallest_training"]), str(r["sample"]["people"]) if r else "—"])
    ranks = table(["Study", "Baseline", "Direct", "Graph", "Diagonal", "Paired people",
                   "Pairs", "Largest site"], ranks, "Within-site rankings")
    flow = table(["Code", "Primary", "Allowed", "Known", "Eligible", "Positive",
                  "Mapped", "Min. training", "Mixed"], flow, "Cohort selection")
    more = "".join(detail(data, code) for code in TESTS)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Gene Dock 3.1 · Five cancer groups</title><style>{CSS}</style></head>
<body><header><div><div class="brand" style="padding:0"><b>Gene Dock &nbsp; / &nbsp; 3.1</b><b>TCGA · RESEARCH</b></div>
<h1>Do rare gene changes improve the ranking of tumour features?</h1>
<p>Five cancer groups, six public projects and {total:,} eligible cases. Each test asks how well
a model distinguishes two recorded categories among people from the same tissue source site.</p>
</div></header><main>
<section class="finding"><div class="tag">Main finding</div>
<h2>No consistent gain from adding rare gene identities</h2>
<p>The direct model made small gains in lung, colon and prostate cancer. All three gains reversed
when each site had equal weight. In the separate colon-to-rectum test, both additions
performed worse than the baseline. One site supplied 81.6% of that test’s pairs.</p>
<p class="note">These exploratory results describe recorded pathology. They do not establish a diagnosis,
a treatment effect or performance in a new healthcare system.</p></section>
<section class="card"><div class="tag">01 &nbsp; / &nbsp; Model comparisons</div>
<h2>How much did ranking change?</h2>
<p>Choose a comparison. A point to the right of zero favours the first model. The line
shows a 95% interval from resampling sites with predictions held fixed.</p>
{buttons}{plots}
<p class="hint">The first five rows hold out one site at a time. The last row tests a colon model
on a separate rectal project. The intervals above omit the uncertainty of fitting the model again.
See the refit intervals below.</p></section>
<section><div class="tag">02 &nbsp; / &nbsp; Scores</div><h2>Within-site AUROC</h2>
<p>A score of 0.60 means the model earned 60% of the available ranking points.
A correctly ordered pair earns one point and a tie earns half. A person may appear in many pairs.
The last column shows the share of pairs from the largest contributing site.</p>{ranks}
<p class="note"><b>Baseline</b> uses common gene and pathway features plus mutation counts.
<b>Direct</b> adds similarities between rare gene and pathway hits. <b>Graph</b> adds
similarities after projecting rare hits through a reference network. <b>Diagonal</b> keeps
only the self-similarity part of the direct addition. Compare models within each row because the
outcomes and populations differ. Scroll sideways for full tables on narrow screens.</p></section>
<section><div class="tag">03 &nbsp; / &nbsp; Sensitivity</div><h2>What changes when sites are removed?</h2>
<p>Open a study to see all five comparisons. Refit intervals use a delete-one-site jackknife,
recalculating gene frequencies, eligibility and models. Fixed intervals use 10,000 site resamples.
Equal sites gives every informative site the same weight. Omit one site shows the range after
removing one site at a time from scoring, with predictions fixed.</p>
<p class="hint">Effective site count falls as a few sites supply more pairs. Concentrated data make
both interval estimates fragile. These are exploratory comparisons without multiplicity adjustment.</p>
<div style="margin-top:18px">{more}</div></section>
<section class="card"><div class="tag">04 &nbsp; / &nbsp; Selection</div>
<h2>Who entered each study?</h2>{flow}
<p>Start with primary tumours. Require prior treatment recorded as “No” and apply the
ovarian serous and pancreatic ductal restrictions. Keep known outcomes and match one
primary tumour aliquot with a reported mutation row per person. Positive means the first
outcome category in each study heading. N1c counts as an N category even when no lymph node
is positive. The outcome categories come from clinical records.</p>
<p>Mapped cases have at least one qualifying hit in the graph. Mixed cases have both common
and rare mapped features under their training fold. Only mixed cases at a site with both
outcomes form evaluation pairs. All eligible cases count toward training frequencies when
their site is in training.</p>
<h3>Why the rectal row has no internal estimate</h3>
<p>Holding out the largest READ site left 82 training cases. One observed hit then exceeds
1%, so the model cannot learn the rare component under the original rule. The separate
transfer test uses only COAD for training and counts READ cases once in the total above.</p>
</section></main><footer><div>
<b>Gene Dock 3.1 · Retrospective research only</b>
<p>Based on data generated by the TCGA Research Network, distributed by UCSC Xena from
GDC releases 40.0 and 41.0. Reference network from STRING, Reactome and DepMap.
The source distribution includes the study design, file checksums, methods, full credits
and aggregate results. This report works offline.</p>
</div></footer></body></html>
"""
