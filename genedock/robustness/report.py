"""Offline V3.5 comparison explorer. Render only checked aggregate numbers."""
from math import ceil

from ..adaptive.report import RECIPES
from ..series.report import LABEL, QUESTION, table
from . import ARMS, CONTRASTS, POLICIES, STUDIES


NAMES = dict(RECIPES, guarded="Guarded", restricted="Restricted",
             adaptive="Adaptive", reference="Reference")
TITLES = dict(LABEL, **{"CPTAC_LUAD": "CPTAC-3 lung", "CPTAC_PAAD": "CPTAC-3 pancreas"})
ENDPOINTS = dict(QUESTION, CPTAC_LUAD="CPTAC-3 lung · pathological N1–3 vs N0",
                 CPTAC_PAAD="CPTAC-3 pancreas · pathological N1–3 vs N0")
RULES = ("restricted", "guarded")
OTHERS = ("adaptive", "anchor", "reference", "genes")
PANELS = tuple(f"{rule}_{other}" for rule in RULES for other in OTHERS)

CSS = """
*{box-sizing:border-box}
body{margin:0;background:#f2f6f5;color:#16323b;font:16px/1.5 system-ui,sans-serif}
.wrap{width:min(1090px,100%);margin:auto;padding:0 26px}
header{background:#102f38;color:white;padding:24px 0 34px;border-bottom:4px solid #66cfb7}
.brand,nav .wrap{display:flex;justify-content:space-between;flex-wrap:wrap;gap:8px 18px}
.brand,.kicker{font-size:.76rem;text-transform:uppercase;letter-spacing:.11em;font-weight:720}
.brand{color:#a6eddf}.kicker{color:#09685d;margin:0 0 7px}
h1,h2,h3,h4,p{margin:0}
h1,h2,h3{line-height:1.16;letter-spacing:-.035em}
h1{font-size:clamp(1.9rem,4.2vw,3rem);margin:24px 0 14px}
h2{font-size:clamp(1.38rem,3vw,1.85rem);margin-bottom:10px}
h3{font-size:1.25rem;margin:0 0 5px}h4{font-size:1.01rem;margin:18px 0 6px}
p{max-width:92ch}p+p{margin-top:11px}
header p{color:#e2f1f3;font-size:1.06rem;max-width:82ch}
nav{background:white;border-bottom:1px solid #d4e0de}nav .wrap{justify-content:flex-start;gap:0 24px}
nav a{padding:12px 0;color:#155950;text-decoration:none;font-weight:660;font-size:.9rem}
nav a:hover,summary:hover{text-decoration:underline}
section{margin:28px 0;scroll-margin-top:14px}
.box,.duo article,details{background:white;border:1px solid #cededb;border-radius:12px;padding:22px 24px}
.duo{display:grid;grid-template-columns:1fr 1fr;gap:16px;margin:15px 0}
.duo article{min-width:0;padding:18px 20px}.duo p{font-size:.94rem}
.duo strong{display:block;font-size:1.53rem;line-height:1.17;letter-spacing:-.03em;margin:6px 0 10px}
.duo h3{color:#075d55;font-size:.99rem;letter-spacing:normal}
.note,small{font-size:.88rem;color:#425f67}small{display:block;font-size:.8rem}
fieldset{border:0;padding:0;margin:8px 0 0;min-width:0}
legend{font-size:.88rem;font-weight:650;padding:0;margin-bottom:14px}
.control{display:inline-block;font-weight:660;font-size:.88rem;margin:0 10px 8px 0;min-width:86px}
input{position:absolute;opacity:0;width:1px;height:1px;margin:0}
label{display:inline-block;font-size:.89rem;font-weight:630;padding:6px 14px;background:#f8faf9;
border:1px solid #a7bfbb;border-radius:20px;margin:0 6px 8px 0;cursor:pointer}
label:hover{border-color:#09685d}input:checked+label{background:#105e57;color:#fff;border-color:#105e57}
input:focus-visible+label,:focus-visible{outline:3px solid #de8a22;outline-offset:2px}
.view{display:none;margin-top:10px;border-top:1px solid #cadbd7;padding-top:18px}
.figure{margin:14px 0;font-variant-numeric:tabular-nums}
.plot{display:grid;grid-template-columns:153px minmax(0,1fr) 186px;align-items:center;
padding:6px 0;border-top:1px solid #dde8e6;gap:18px;font-size:.93rem}
.plot .estimate{text-align:right}.estimate b{font-size:1.02rem}
.plot.axis{border:0;font-size:.79rem;color:#466067}
.ticks{position:relative;display:flex;justify-content:space-between;font-size:.75rem}
.ticks span:first-child{transform:translateX(-50%)}.ticks span:last-child{transform:translateX(50%)}
.ticks span:nth-child(2){position:absolute;left:50%;transform:translateX(-50%)}
.track{position:relative;height:32px;border-right:1px solid #c8d9d6;
background:linear-gradient(90deg,#dce6e4 1px,transparent 1px) 0 0/25% 100%}
.track:before{content:"";position:absolute;left:50%;height:100%;border-left:1px dashed #45666e}
.track span,.track i{position:absolute;top:50%;background:#017664}
.track span{height:3px;transform:translateY(-50%)}
.track i{height:12px;width:12px;border-radius:50%;transform:translate(-50%,-50%);box-shadow:0 0 0 1.5px white}
.loss .track span,.loss .track i{background:#a84926}
.tie .track i{border:2px solid #496469;background:white}
.unavailable{color:#597178;background:#f5f7f7;font-size:.85rem;padding:4px 9px}
.plot.transfer{border-top:2px solid #abc4be}
.insight{border-left:4px solid #108273;background:#eef7f5;padding:11px 14px;font-size:.94rem;margin:13px 0}
details{padding:0;margin:10px 0}
summary{padding:14px 18px;font-weight:660;cursor:pointer}
details[open] summary{color:#085e56}
.inside{padding:0 18px 16px}
.scroll{max-width:100%;overflow:auto;margin:12px 0}
table{font-size:.86rem;border-collapse:separate;border-spacing:0;width:100%;font-variant-numeric:tabular-nums}
td,th{white-space:nowrap;text-align:right;padding:9px 10px;border-bottom:1px solid #dee9e6}
th:first-child{text-align:left;position:sticky;left:0;background:white;box-shadow:1px 0 #deebe8}
thead th,thead th:first-child{background:#e9f1ef;color:#33545d}
tbody tr:hover td,tbody tr:hover th{background:#f2f8f6}
tbody th{font-weight:610}
footer{padding:24px 0;background:#deebe8;font-size:.86rem;color:#35555d}
@media(max-width:755px){
body{font-size:15px}.wrap{padding:0 15px}
header{padding:18px 0 23px}header p{font-size:.98rem}.brand{font-size:.69rem}h1{margin:15px 0 12px}
nav .wrap{gap:0 16px}nav a{font-size:.79rem;padding:8px 0}
section{margin:21px 0}.duo{grid-template-columns:1fr;gap:10px}.box,.duo article{padding:15px 14px}
.duo strong{font-size:1.3rem}.plot{grid-template-columns:1fr auto;gap:3px 5px;font-size:.86rem}
.track,.ticks{grid-column:1/-1;grid-row:2;margin:0 20px;height:28px}
.axis .ticks{height:17px}.axis>span{display:none}.plot.axis{padding-bottom:3px}
.unavailable{display:none}.estimate b{font-size:.93rem}.estimate small{font-size:.74rem}
.control{display:block;font-size:.82rem;margin:3px 0 6px}
label{font-size:.8rem;padding:6px 9px;margin:0 5px 6px 0}
summary{padding:13px}.inside{padding:0 12px 14px}.note{font-size:.85rem}
}
@media print{
*{print-color-adjust:exact}body{font-size:9pt;background:white}.wrap{padding:0}
header{background:white;color:#16323b;padding:0 0 10px}header p,.brand{color:#285158;font-size:9pt}
h1{font-size:20pt;margin:9px 0}h2{font-size:15pt}h3{font-size:12pt}
nav,.control,label,legend,fieldset>br{display:none}.box,.duo article{padding:8px 10px}
.duo{grid-template-columns:1fr 1fr;gap:10px}.duo strong{font-size:13pt}
.duo p,.note,.insight{font-size:9pt}section{margin:14px 0}
.figure,.duo article,tr{break-inside:avoid}
.plot{grid-template-columns:110px 1fr 150px;padding:3px 0}
.track,.ticks{grid-column:auto;grid-row:auto;margin:0;height:18px}
.plot.axis>span{display:block}.unavailable{display:block}
.estimate b,.plot{font-size:9pt}.estimate small{font-size:7pt}
.scroll{overflow:visible}td,th{font-size:7.5pt;padding:3px 4px;white-space:normal}
th:first-child{position:static}footer{font-size:8pt}
}
"""


def signed(value, points=False):
    if value is None:
        return "—"
    if value == 0:
        return "0" if points else "0.00000"
    return (f"{value:+g}" if points else f"{value:+.5f}").replace("-", "−")


def span(bounds):
    return " to ".join(map(signed, bounds)) if bounds else "—"


def net(row, first, second):
    return row["models"][first]["points"] - row["models"][second]["points"]


def chart_row(code, row, key, limit):
    name = TITLES[code]
    if row["status"] == "fallback_only":
        return (f'<div class="plot"><b>{name}</b><div class="unavailable">No supported pairs</div>'
                '<div class="estimate">Fallback only</div></div>')
    diff = row["differences"][key]
    delta = diff["delta"]
    low, high = diff["fixed"]
    kind = "gain" if delta > 0 else "loss" if delta < 0 else "tie"
    if code in ("COAD_READ", "CPTAC_LUAD"):
        kind += " transfer"
    scale = 50 / limit
    return f"""<div class="plot {kind}"><b>{name}</b>
<div class="track" aria-hidden="true">
<span style="left:{50 + low * scale:.5f}%;width:{(high-low)*scale:.5f}%"></span>
<i style="left:{50 + delta * scale:.5f}%"></i></div>
<div class="estimate"><b>{signed(delta)}</b><small>{span(diff['fixed'])}</small></div></div>"""


def panel(data, key):
    first, second = CONTRASTS[key]
    title = NAMES[first] + " − " + NAMES[second]
    targets = [c for c in STUDIES if data[c]["status"] != "fallback_only"]
    measures = [data[c]["differences"][key] for c in targets]
    limit = max(.01, ceil(100 * max(abs(v) for d in measures for v in (*d["fixed"], d["delta"]))) / 100)
    plot = "".join(chart_row(c, data[c], key, limit) for c in STUDIES)
    rows = []
    for c in STUDIES:
        r = data[c]
        cells = [TITLES[c], f'{r["pairs"]:,}']
        if r["status"] == "fallback_only":
            cells.extend(["—"] * 7)
        else:
            d = r["differences"][key]
            cells.extend([f'{r["models"][p]["auc"]:.5f}' for p in (first, second)])
            cells.extend([f'{d["gained"]:g}', f'{d["lost"]:g}', signed(net(r, first, second), True),
                          signed(d["equal"]), span(d["omit"])])
        rows.append(cells)
    heads = ["Study", "Pairs", NAMES[first], NAMES[second], "Gained", "Lost", "Net",
             "Equal sites", "Omit one site"]
    counts = [sum((d["delta"] > 0, d["delta"] < 0, d["delta"] == 0)[i] for d in measures)
              for i in range(3)]
    return f"""<div class="view" id="v-{key}" role="region" aria-label="{title}">
<h3>{title}</h3><p class="note">A positive change in AUROC favours {NAMES[first]}.
A negative change favours {NAMES[second]}.</p>
<div class="figure"><div class="plot axis"><span>Study</span><div class="ticks">
<span>−{limit:.2f}</span><span>0</span><span>+{limit:.2f}</span>
</div><span class="estimate">Change &amp; 95% interval</span></div>{plot}</div>
<p class="insight"><b>{NAMES[first]} against {NAMES[second]}</b> &nbsp;·&nbsp;
Higher in <b>{counts[0]}</b> comparisons, lower in <b>{counts[1]}</b> and tied in <b>{counts[2]}</b>.
These counts describe the direction of the estimates. Studies differ in size and share some training data.</p>
<details><summary>{title} · scores, ranking points and site sensitivity</summary><div class="inside">
<p class="note">The first two scores are AUROCs. Each correctly ordered pair earns one point and a tie earns half.
The last two columns show changes in AUROC when sites count equally and the range after omitting one scoring site at a time.
Dashes mark unavailable comparisons.</p>
{table(heads, rows, title + ' details')}</div></details></div>"""


def controls():
    switches, styles = [], []
    for group, keys, title in (("rule", RULES, "Test rule"), ("other", OTHERS, "Compare to")):
        switches.append(f'<span class="control">{title}</span>')
        for index, name in enumerate(keys):
            ids = ' '.join('v-' + k for k in PANELS if name in CONTRASTS[k])
            checked = ' checked' if index == 0 else ''
            switches.append(f'<input type="radio" id="{name}" name="{group}" aria-controls="{ids}"{checked}>'
                            f'<label for="{name}">{NAMES[name]}</label>')
        switches.append("<br>")
    for key in PANELS:
        a, b = CONTRASTS[key]
        styles.append(f"#{a}:checked~#{b}:checked~#v-{key}" + "{display:block}")
    return "".join(switches), "".join(styles)


def choices(data):
    rows = []
    for c in STUDIES:
        row = data[c]
        cells = [TITLES[c], f'{row["decisions"]:,}', f'{row["pairs"]:,}']
        for p in RULES:
            x = row["choices"][p]
            if row["status"] == "fallback_only":
                cells.extend(["—", "—"])
            else:
                cells.extend([str(x["decisions_changed"]), f'{x["pairs_changed"]:,}'])
        rows.append(cells)
    return table(["Study", "Decisions", "Pairs", "Guarded switches", "Pairs affected",
                  "Restricted switches", "Pairs affected"], rows, "How often each rule changed the model")


def detail(code, row):
    pooled = row["sites"] is None
    rows = []
    for name in (*POLICIES, *ARMS):
        model = row["models"][name]
        kind = "Selector" if name in POLICIES else "Fixed"
        cells = [NAMES[name], kind, f'{model["auc"]:.5f}', f'{model["points"]:g}']
        if not pooled:
            cells.extend([f'{model["largest"]:g}', f'{model["points"]-model["largest"]:g}'])
        rows.append(cells)
    headers = ["Model", "Type", "AUROC", "Points"]
    text = f'{row["people"]:,} people contributed {row["pairs"]:,} pairs'
    if not pooled:
        headers.extend(["Largest site", "Other sites"])
        text += (f' at {row["sites"]} informative sites. The largest site accounted for '
                 f'{row["largest_pairs"]:,} pairs ({row["largest_pairs"]/row["pairs"]:.1%}).')
    else:
        text += " in a pooled test. Comparable collection sites were unavailable."
    if row["status"] == "fallback_only":
        text += " Every selector used the baseline on all scored pairs because training support was insufficient."
    if row["source"]:
        text += " The source study chose " + ", ".join(
            NAMES[row["source"][p]] + " for " + NAMES[p] for p in POLICIES
        ) + "."
    return f"""<details><summary>{ENDPOINTS[code]}</summary><div class="inside">
<p>{text}</p>{table(headers, rows, TITLES[code]+' model scores')}</div></details>"""


def diagnostic_table(data):
    rows = []
    for code in STUDIES:
        d = data[code]["diagnostics"]["anchor"]
        runs = " / ".join(str(d[name]) for name in ("better", "even", "worse"))
        rows.append([TITLES[code], str(d["tested_decisions"]), f'{d["tested_pairs"]:,}',
                     signed(d["inner_delta"]), signed(d["outer_delta"]),
                     runs if d["tested_pairs"] else "—"])
    return table(["Study", "Decisions", "Pairs", "Training Δ", "Test Δ", "Better / tied / worse"],
                 rows, "Adaptive model compared to baseline where different")


def concentration(data):
    colon, ov = data["COAD"], data["OV"]
    largest = ov["models"]["adaptive"]["largest"] - ov["models"]["reference"]["largest"]
    rest = net(ov, "adaptive", "reference") - largest
    d = colon["diagnostics"]["anchor"]
    better = sum(net(colon, arm, "anchor") > 0 for arm in ARMS[1:])
    return f"""<div class="duo"><article><h3>Colon · Adaptive minus baseline</h3>
<strong>{signed(d['inner_delta'])} → {signed(d['outer_delta'])}</strong>
<p>On the {d['tested_pairs']:,} pairs where Adaptive changed the baseline model, its average
AUROC advantage on training sites reversed in testing. Overall, {better} of {len(ARMS)-1} fixed alternatives beat
baseline. Adaptive trailed it by {abs(net(colon,'adaptive','anchor')):g} points.</p></article>
<article><h3>Ovary · Adaptive minus Reference</h3>
<strong>{signed(largest,True)} vs {signed(rest,True)} points</strong>
<p>The largest site supplied {ov['largest_pairs']:,} of {ov['pairs']:,} pairs. Adaptive lost
{abs(largest):g} points there and gained {rest:g} across all other sites combined.
That concentration makes the result sensitive to which sites contribute.</p></article></div>"""


def html(data):
    switches, styles = controls()
    panels = "".join(panel(data, k) for k in PANELS)
    scores = "".join(detail(code, data[code]) for code in STUDIES)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Gene Dock V3.5 | Model selection and robustness</title>
<style>{CSS}{styles}</style></head><body>
<header><div class="wrap"><div class="brand"><span>Gene Dock &nbsp; / &nbsp; V3.5</span>
<span>Retrospective research</span></div>
<h1>When should a model selector fall back?</h1>
<p>Neither fallback beat the four-choice selector on pair-weighted AUROC in any of the seven
supported comparisons. Both used the same 13 models and study records as V3.4.
The four-model workflow remains the default.</p>
</div></header>
<nav aria-label="Report sections"><div class="wrap">
<a href="#compare">Compare rules</a><a href="#sites">Site effects</a>
<a href="#scores">Model scores</a><a href="#methods">Methods</a></div></nav>
<main class="wrap">
<section id="compare"><div class="kicker">01 &nbsp; / &nbsp; Model selection</div>
<h2>Two ways to handle an unstable choice</h2>
<p><b>Adaptive</b> chooses among 13 fixed models. <b>Reference</b> chooses among four without
network propagation. A choice is stable if its advantage holds when each training site’s
validation results are left out in turn. The figures below compare each new rule with Adaptive.
One correctly ordered pair earns one point.</p>
<div class="duo"><article><h3>Restricted · return to Reference</h3>
<strong>{signed(net(data['OV'],'restricted','adaptive'),True)} points in ovarian cancer</strong>
<p>Keep the Adaptive choice only when it consistently beats Reference. Returning to Reference
also recovered {net(data['COAD_READ'],'restricted','adaptive'):g} points in the rectal transfer,
but the rule lost {abs(net(data['PRAD'],'restricted','adaptive')):g} points in prostate.</p></article>
<article><h3>Guarded · return to baseline</h3>
<strong>{signed(net(data['OV'],'guarded','adaptive'),True)} points in ovarian cancer</strong>
<p>Keep the Adaptive choice only when it consistently beats the baseline of common gene changes
and counts. This rule lost {abs(net(data['CPTAC_PAAD'],'guarded','adaptive')):g} points in the
CPTAC-3 pancreatic study.</p></article></div>
<p class="insight"><b>The comparator matters.</b> In ovarian cancer, Restricted tied Reference
and still finished {abs(net(data['OV'],'restricted','anchor')):g} points below baseline.
Its 95% interval against Adaptive includes zero.</p>
<div class="box">
<h3>Change in ranking performance</h3>
<p class="note">Dots show changes in AUROC. Lines show 95% intervals with predictions held fixed.
The scale adjusts to each comparison. Open the table below the chart for exact scores and site effects.</p>
<fieldset><legend>Choose the two approaches to compare</legend>
{switches}{panels}</fieldset>
<p class="note">The Exact genes model adds rare gene identities to baseline. The first five rows use held-out TCGA sites. The last three transfer a choice to a separate target.
All {data['PAAD']['pairs']:,} TCGA pancreatic pairs used baseline fallback, so they cannot distinguish selectors.</p>
</div></section>
<section id="sites"><div class="kicker">02 &nbsp; / &nbsp; Site effects</div>
<h2>Did the advantage carry over?</h2>
<p>Each site can contribute a different number of pairs. A favourable average during model selection
can disappear when the chosen model reaches the held-out site.</p>
{concentration(data)}
<details><summary>Training vs test performance when Adaptive moved away from baseline</summary>
<div class="inside"><p class="note">Only decisions with support, scored pairs and a different choice enter this table.
Both columns show changes in AUROC against baseline. Training uses internal validation scores for each decision.
Both averages weight decisions by their test pair counts for this retrospective check.
The final column counts decisions. A dash means no eligible comparison.</p>
{diagnostic_table(data)}</div></details>
<details><summary>How many choices did the new rules change?</summary><div class="inside">
<p class="note">Switches count choices that differ from Adaptive. A site with no eligible pairs
can still receive a decision. A changed model can leave pair rankings unchanged.
A transfer study makes one decision on the source dataset.</p>
{choices(data)}</div></details></section>
<section id="scores"><div class="kicker">03 &nbsp; / &nbsp; Eight analyses</div>
<h2>Scores for each recorded outcome</h2>
<p>AUROC describes how often the model ranks a person with the first recorded outcome above one
with the second, giving half credit for ties. Each study compares models on identical pairs.
People may occur in multiple pairs.</p>
{scores}</section>
<section id="methods" class="box"><div class="kicker">04 &nbsp; / &nbsp; Study design</div>
<h2>How the rules were tested</h2>
<h4>Test one site at a time</h4>
<p>For each internal test we set aside a site. The remaining sites took turns as validation data to
choose the models. The stability check requires a positive gain with both equal weight per pair and
equal weight per site, first across all validation sites and then after dropping each site's contribution
in turn. This check keeps the fitted predictions fixed. A tie fails the check.</p>
<h4>Separate selection from scoring</h4>
<p>Only training data informed the choice. For transfer, the source study supplied one decision.
The rectal study uses sites within the target. CPTAC-3 results pool pairs because comparable site
labels were unavailable. Prior treatment and participant overlap could not be fully verified
for these external studies. They provide no independent prostate test.</p>
<h4>Read the intervals cautiously</h4>
<p>We resampled scoring sites 10,000 times, or people within each outcome group for CPTAC-3.
These intervals exclude variation from refitting models and making new selections.
Omitting one scoring site also holds predictions fixed. Reusing studies from earlier development
makes these comparisons exploratory. No correction for multiple testing was applied.</p>
<p><b>Research use only.</b> These rankings establish no clinical benefit and cannot guide treatment.</p>
</section></main><footer><div class="wrap">Gene Dock V3.5 · Model selection and robustness · Offline report
<br>TCGA and CPTAC-3 via UCSC Xena GDC · STRING, Reactome and DepMap.
See NOTICE.md and docs/ROBUSTNESS.md in the source distribution for data credits and reproduction instructions.</div></footer>
</body></html>
"""
