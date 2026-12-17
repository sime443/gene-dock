"""Standalone research report. All controls work without JavaScript or a server."""

from .. import check
from ..series.report import CSS, LABEL, QUESTION, bounds, fmt, table
from . import ARMS, CODES, COMPARISONS, DRAWS
from .results import TARGETS, entries, graph_pairs, network

EXTRA = """
header{background:#122f39;padding:26px 0 34px;border-bottom:0}
h1{font-size:clamp(2rem,4.7vw,3.4rem);max-width:910px;margin-top:26px}
header p{max-width:810px}header .brand{color:#a3e7d7}
nav{border-bottom:1px solid #cddee0;background:#fff}
nav div{max-width:1110px;margin:auto;display:flex;flex-wrap:wrap;padding:0 28px;gap:0 26px}
nav a{color:#155b5a;text-decoration:none;font-size:.86rem;padding:12px 0;font-weight:650}
nav a:hover{text-decoration:underline}main{padding-bottom:12px}
.card{background:white;border-radius:12px;border:1px solid #d4e2df;padding:24px 26px;margin:18px 0}
h2{margin-bottom:12px}h3{font-size:1.12rem}h3:first-child{margin-top:0}
.pair{display:grid;grid-template-columns:1fr 1fr;gap:18px}
.pair .card{margin:0;min-width:0}
.tag{letter-spacing:.1em}strong{font-weight:690}
.plot{grid-template-columns:155px 1fr 185px;gap:16px;padding:7px 0}
.plot .track{height:37px}.track.loss span,.track.loss i{background:#a5472c}
.track.same i{background:white;border:2px solid #526e73}.track.none:before{display:none}
.track.none{display:grid;align-items:center;background:#f2f4f3;border:0}
.track.none small{padding:0 10px}.value small{font-size:.76rem}
.notes{margin-top:16px;font-size:.89rem;color:#455f63}
.callout{font-size:.98rem;border-left:4px solid #087c6b;padding:3px 0 3px 16px;margin-top:18px}
.tight{font-variant-numeric:tabular-nums;font-weight:730;font-size:1.9rem;letter-spacing:-.03em;margin:6px 0}
code{color:#14565f}section[id]{scroll-margin-top:12px}
.card .scroll{margin:8px 0 12px}td,th{padding:10px}tbody tr:last-child{border-top:1px solid #dce5e4}
.scroll th:first-child{position:sticky;left:0;background:white;box-shadow:1px 0 #dce5e4}
.scroll thead th:first-child{background:#eaf0ef}.scroll tbody th{font-weight:600}
select,summary{cursor:pointer}.inside{padding-top:5px}summary{line-height:1.35}
.widehint{display:none}
.view{margin-top:19px;padding-top:15px;border-top:1px solid #c7dbd8}
.view h4{margin:20px 0 11px;font-size:1rem}
.outcomes{font-size:.94rem;color:#3a5660}.view .plot.labels{padding-top:18px}
.card .tag+h3{margin-top:6px}.card p+details{margin-top:14px}
.notes{border-top:1px solid #d9e4e4;padding-top:12px}
.bars{display:flex;align-items:center;gap:8px;font-variant-numeric:tabular-nums}
.meter{height:9px;flex:1;background:#dce7e5;border-radius:2px}
.meter i{display:block;background:#086f65;height:100%;border-radius:2px}
#c3:checked~.v3{display:block}
@media screen and (max-width:880px){.widehint{display:block;margin:0 0 9px}}
@media(max-width:800px){
.pair{grid-template-columns:1fr;gap:10px}
.plot{grid-template-columns:1fr auto;gap:2px 5px;padding:9px 0}
.plot .track{height:30px;grid-row:2;grid-column:1/-1;margin:0 18px}
.plot .ticks{grid-row:2;grid-column:1/-1;margin:0 18px}
.plot.labels>span{display:none}.plot.labels{padding-bottom:2px}
}
@media(max-width:610px){
nav div,main,header div,footer div{padding-left:15px;padding-right:15px}
nav div{gap:0 16px}nav a{padding:9px 0;font-size:.8rem}
header{padding:19px 0 23px}header p{font-size:.99rem}
h1{margin:18px 0 12px}h2{font-size:1.36rem}section{margin:24px 0}
.card{padding:16px 13px;margin:13px 0}.pair .card{padding:15px}
td,th{padding:9px 8px;font-size:.83rem}.inside{padding:0 9px 12px}
label{margin:8px 3px 0 0}body{font-size:.96rem}.brand{letter-spacing:.07em}
.value small{font-size:.71rem}.plot strong{font-size:.84rem}.value b{font-size:.95rem}
.track.none small{font-size:.72rem}.tight{font-size:1.65rem}
}
@media print{
nav,.switch{display:none}.pair{display:block}.card{padding:8px 12px;margin:9px 0;break-inside:auto}
.view{margin:8px 0;padding-top:8px}.view h4{margin:9px 0}.outcomes,.note,.notes,.callout{font-size:9pt}
body{font-size:9pt}header{background:white;padding-bottom:3px}header .brand{color:#164145}
h1{font-size:19pt;margin:9px 0 7px}header p{font-size:10pt}h2{font-size:14pt;margin-bottom:7px}
#choices{margin-top:10px}.outcomes{margin-top:6px}.plot.labels{margin:2px 0}
.view .plot{padding:3px 0}.view .plot strong,.view .value b{font-size:9pt}
.view .value{line-height:1.2}.view .plot.labels{padding-top:3px}.view .callout{margin-top:8px}
.view .scroll{margin:5px 0}.view h3{font-size:11pt;margin-bottom:2px}
tr{break-inside:avoid}
main,header div,footer div{padding:0}.plot{grid-template-columns:120px 1fr 160px}
.plot .track,.plot .ticks{grid-row:auto;grid-column:auto;height:19px;margin:0}
.plot.labels>span{display:block}.plot{break-inside:avoid}.plot .value small{font-size:7pt}
table{width:100%}td,th{padding:5px;font-size:7pt}.scroll th:first-child{position:static}
h2,h3{break-after:avoid}section{margin:17px 0}.scroll{overflow:visible}
*{print-color-adjust:exact}
}
"""

TABS = (("primary", "Adaptive − reference"),
        ("adaptive_base", "Adaptive − baseline"),
        ("squared_effect", "Sharpened − graph"),
        ("hybrid_genes", "Blend − genes"))
QUESTIONS = {
    "primary": "Does adding nine network options improve on choosing from four options without propagation?",
    "adaptive_base": "How does a choice of 13 models compare with always using common changes and hit counts?",
    "squared_effect": "What changes when the two-layer graph model squares each similarity to reduce weak matches?",
    "hybrid_genes": "Does a 50/50 blend of rare genes and the two-layer graph beat exact rare genes alone?",
}
RECIPES = dict(anchor="Baseline", genes="Exact genes", path="Pathways", direct="Direct blend",
               quarter="Quarter graph", physical="Physical", dependency="Dependency",
               graph="Graph", hybrid="Genes + graph", gene_physical="Genes + physical",
               gene_dependency="Genes + dependency", squared="Sharpened",
               gene_squared="Genes + sharpened", fallback="Fallback", reference="Reference",
               adaptive="Adaptive")


def auc(row, name):
    return f'{row["models"][name]["auc"]:.4f}'


def interpretation(data, key):
    """Keep every statement with the contrast that supports it."""
    studies = data["studies"]

    def points(code):
        d = studies[code]["differences"][key]
        return d["gained"] - d["lost"]

    def net(code):
        return f'{points(code):+g}'.replace("-", "−")

    if key == "primary":
        prostate = studies["PRAD"]
        pair_count = prostate["support"]["pairs"]
        delta = prostate["differences"][key]["delta"]
        return (
            f'<b>Prostate gained {points("PRAD"):g} net points in {pair_count:,} pairs</b> '
            f'({delta:+.5f} AUROC). The interval reaches zero. The net change was {net("OV")} '
            f'in ovary and {net("COAD_READ")} for transfer to rectum. The lung choices were '
            'identical on scored pairs. In colon the sign reverses when sites have equal weight.'
        )
    if key == "adaptive_base":
        return (
            f'<b>Relative to baseline, the adaptive rule gained points in lung ({net("LUAD")}) '
            f'and prostate ({net("PRAD")}).</b> In lung it used no network on any scored pair. '
            'This comparison includes the effect of exact genes and other choices without propagation.'
        )
    if key == "squared_effect":
        return (
            f'<b>Sharpening recovered {points("OV"):g} net points in ovary</b>. '
            'It also helped in pancreas and on transfer to rectum. '
            f'Colon moved in the opposite direction ({net("COAD")} points). Both models are fixed.'
        )
    check(key == "hybrid_genes", "Unexpected comparison")
    return (
        f'<b>The fixed blend gained {points("PRAD"):g} net points in prostate</b> but lost points '
        f'in ovary ({net("OV")}), pancreas ({net("PAAD")}) and transfer to rectum '
        f'({net("COAD_READ")}). This blend uses both network layers. The separate “Genes + physical” '
        'candidate uses just one layer.'
    )


def difference(data, series, idx, key, title):
    """One independent view owns the labels, plot, interpretation and matching table."""
    def pos(v):
        check(-.2 <= v <= .2, "Plot range exceeded")
        return 50 + v * 250

    first, second = COMPARISONS[key]
    axis = ('<div class="plot labels"><span>Study</span><div class="ticks">'
            '<span>−.20</span><span>−.10</span><span>0</span><span>+.10</span>'
            '<span>+.20</span></div><span>Change · 95% interval</span></div>')
    lines, rows = [], []
    for code in CODES:
        r = data["studies"][code]
        s = r["support"]
        n = s["pairs"]
        d = r["differences"][key]
        v = d["delta"]
        lo, hi = map(pos, d["fixed"])
        state = "loss" if v < 0 else ("same" if v == 0 else "gain")
        if first == "adaptive" and not s["supported_pairs"]:
            track = f'<div class="track none"><small>All {n:,} pairs used the baseline</small></div>'
            val = '<strong>Fallback only</strong>'
            cells = ("—", auc(r, second) if second == "anchor" else "—", "—", "—", "—")
        else:
            track = (f'<div aria-hidden="true" class="track {state}">'
                     f'<span style="left:{lo:.4f}%;width:{hi-lo:.4f}%"></span>'
                     f'<i style="left:{pos(v):.4f}%"></i></div>')
            sub = "Same choices on scored pairs" if key == "primary" and code == "LUAD" else bounds(d["fixed"])
            val = f'<b>{fmt(v) if v else "0.0000"}</b><small>{sub}</small>'
            net = d["gained"] - d["lost"]
            cells = (auc(r, first), auc(r, second), fmt(d["equal"]) if d["equal"] else "0.0000",
                     f'{d["gained"]:g} / {d["lost"]:g}', f'{net:+g}'.replace("-", "−") if net else "0")
        lines.append(f'<div class="plot"><strong>{LABEL[code]}</strong>{track}'
                     f'<div class="value">{val}</div></div>')
        rows.append((LABEL[code], series[code]["result"]["sample"]["paired_people"],
                     f"{n:,}", *cells))
    headings = ("Study", "People", "Pairs", RECIPES[first], RECIPES[second],
                "Equal-site Δ", "Won / lost", "Net points")
    fallback = (' A dash means that the selector had to fall back to baseline on every scored pair. '
                'Those pairs cannot test the value of selection.' if first == "adaptive" else '')
    return (
        f'<div class="view v{idx}" id="panel{idx}" role="region" aria-labelledby="heading{idx}">'
        f'<h3 id="heading{idx}">{title}</h3><p class="note">{QUESTIONS[key]}</p>'
        + axis + "".join(lines) +
        f'<p class="callout">{interpretation(data, key)}</p>'
        f'<h4>{title} · AUROC and ranking points</h4>'
        '<small class="widehint">Scroll across the table to compare all columns.</small>' +
        table(headings, rows, title + " scores and points") +
        '<p class="note">People count only if they contribute a pair. Points compare the first '
        'model with the second. Equal-site Δ gives each informative site the same weight, '
        f'whereas the plot gives each pair the same weight.{fallback}</p></div>'
    )


def choice_tables(data, series):
    selections = []
    for key in CODES:
        for name in ("reference", "adaptive"):
            selected = data["studies"][key]["choices"][name]
            for arm in (*ARMS, "fallback"):
                x = selected[arm]
                if x["splits"]:
                    selections.append((LABEL[key], RECIPES[name], RECIPES[arm],
                                       x["splits"], f'{x["pairs"]:,}'))
    r = data["studies"]["PRAD"]
    n = r["support"]["pairs"]
    model = r["models"]
    net = model["adaptive"]["points"] - model["genes"]["points"]
    blend = r["choices"]["adaptive"]["gene_physical"]["pairs"]
    share = series["COAD_READ"]["result"]["sample"]["maximum_share"]
    supported = data["studies"]["PAAD"]["support"]["supported_splits"]
    return (
        '<div class="card"><div class="tag">Training-site choices · Adaptive and reference</div>'
        '<h3>Which prostate model actually made the predictions?</h3>'
        f'<p>The adaptive selector scored <b>{auc(r, "adaptive")}</b>. It used a network on '
        f'{graph_pairs(r):,} of {n:,} pairs. Its advantage over always using exact rare genes '
        f'({auc(r, "genes")}) was {net:g} net points.</p>'
        f'<p>The best fixed prostate candidate in hindsight scored <b>{auc(r, "gene_physical")}</b>. '
        'It combined exact genes with the physical network alone. The adaptive selector chose that '
        f'combination on just {blend:,} pairs. Its fixed result needs a fresh test because we identified '
        'it after examining the scores.</p>'
        '<details><summary>Adaptive and reference choices by study</summary><div class="inside">'
        '<p>Each held-out site gets one decision. Colon training supplies a single decision for '
        f'all rectal sites. One site contributes {share:.1%} of rectal pairs. In the pancreatic '
        f'study, {supported} splits supported selection, but none contributed a pair.</p>' +
        table(("Study", "Selector", "Recipe", "Decisions", "Pairs"), selections,
              "Adaptive and reference selection counts") + '</div></details></div>'
    )


def dilution(data, diag):
    rows = []
    for code, r, n, _ in entries(data):
        label = LABEL[code] if code in CODES else "CPTAC · " + LABEL[code[6:]]
        reach = r.get("effective")
        size = f'{reach["graph"]:.1f} → {reach["squared"]:.1f}' if reach else "—"
        rows.append((label, size, auc(r, "anchor"), auc(r, "graph"), auc(r, "squared"),
                     f'{diag[code]["points"]/n:.4f}', auc(r, "genes"), auc(r, "hybrid")))
    return table(("Study", "Neighbours", "Baseline", "Graph", "Sharpened", "Restored",
                  "Genes", "Blend"), rows, "Fixed-model sensitivity comparisons")


def controls(data):
    rows = []
    for code in CODES:
        real, low, middle, high, better = network(data, code)
        rows.append((LABEL[code], f"{real:.4f}", f"{middle:.4f}", f"{low:.4f} – {high:.4f}",
                     f'<div class="bars"><span>{better} / {DRAWS}</span><span class="meter">'
                     f'<i style="width:{100*better/DRAWS:.3f}%"></i></span></div>'))
    return table(("Study", "Original", "Control median", "Control range", "At least as high"),
                 rows, "Relabelled graphs versus original")


def targets(data):
    cards = []
    for key in TARGETS:
        r = data["external"][key]
        d = r["differences"]["graph_base"]
        cards.append(f"""<div class="card"><div class="tag">{LABEL[key]} · {r['evaluated']} scored
        of {r['eligible']} eligible</div><h3>Both chose {RECIPES[r['adaptive']].lower()}</h3>
        <div class="tight">{auc(r, "adaptive")} <small>Selected AUROC · {r['positive']} positive,
        {r['negative']} negative</small></div><p>Fixed graph {auc(r, "graph")} vs baseline
        {auc(r, "anchor")}. The difference was <b>{fmt(d['delta'])}</b>.</p>
        <small>95% interval {bounds(d['fixed'])}</small></div>""")
    return "".join(cards)


def full_scores(data):
    tables = []
    for key, r, n, state in entries(data):
        external = state == "source_selection"
        code = key[6:] if external else key
        label = ("CPTAC-3 · " if external else "TCGA · ") + LABEL[code]
        rows = [(RECIPES[arm], f'{r["models"][arm]["points"]:,.1f}', auc(r, arm),
                 fmt((r["models"][arm]["points"] - r["models"]["anchor"]["points"])/n))
                for arm in ARMS]
        tables.append(f'<details><summary>{label} · {n:,} pairs</summary><div class="inside">'
                      f'<p>{QUESTION[code]}</p>' +
                      table(("Model", "Points", "AUROC", "Δ vs baseline"), rows, label) +
                      '</div></details>')
    return "".join(tables)


def html(data, diag, series):
    toggles = "".join(f'<input type="radio" name="comparison" id="c{i}" aria-controls="panel{i}"'
                      + (' checked' if i == 0 else '') + f'><label for="c{i}">{name}</label>'
                      for i, (_, name) in enumerate(TABS))
    plots = "".join(difference(data, series, i, *tab) for i, tab in enumerate(TABS))
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Gene Dock V3.4 | Frozen V3.3 network comparisons</title>
<style>{CSS}{EXTRA}</style></head><body>
<header><div><div class="brand"><span>Gene Dock / V3.4</span><span>Research only</span></div>
<h1>Does a network help rank tumour profiles?</h1>
<p>In the V3.3 results, offering network models helped in some studies and hurt in others. This V3.4 report uses the original models and scores. The 13-model selector remains experimental.</p>
</div></header>
<nav aria-label="Sections"><div><a href="#choices">Comparisons</a><a href="#dilution">Dilution</a>
<a href="#controls">Controls</a><a href="#external">External tests</a><a href="#scores">All scores</a></div></nav>
<main>
<section id="choices"><div class="tag">01 / Held-out sites · TCGA</div>
<h2>What changes when a model can use a network?</h2>
<p>The <strong>reference selector</strong> chooses among four options — baseline, exact rare genes, pathways or a blend of genes and pathways.
The <strong>adaptive selector</strong> adds nine options that use one or both network layers.
Both make their choices on training sites alone. All candidates share a baseline of common changes and hit counts.</p>
<p class="outcomes"><b>Outcomes compared</b> · Prostate uses Gleason pattern sums 8–10 vs 4–7. Ovary uses FIGO stage IV vs I–III. The other studies use pathological N1–3 vs N0. Each study ranks a recorded category. No scores are pooled across diseases.</p>
<div class="card" role="group" aria-label="TCGA comparison">
<p class="note"><span class="switch">Choose a comparison to update the chart, interpretation and table. </span>The dots show changes in AUROC, the fraction of positive–negative pairs ranked correctly with half credit for ties. Values right of zero favour the first model.</p>
{toggles}{plots}
<p class="notes">The lines show descriptive 95% intervals from resampling informative sites 10,000 times with fixed predictions. They omit uncertainty from retraining and choosing a model. Pairs can share people.</p></div>
{choice_tables(data, series)}
</section>
<section id="dilution"><div class="tag">02 / Fixed models</div>
<h2>Does sharpening recover lost points?</h2>
<p>Squaring each similarity gives weaker matches less influence. For ovarian cancer the median effective number of training neighbours fell from 264 to 122. This recovered <strong>105 of 124 lost ranking points</strong>. The baseline still led by 19 points. The same adjustment hurt on the external pancreatic data.</p>
<div class="card">{dilution(data, diag)}
<p class="note">Neighbours show the median effective count before and after sharpening. The restored column puts the original self-similarity back on the diagonal after squaring. This extra check changed at most two points in any study. It was added after scoring and was never eligible for selection.</p></div>
<p>The blend gives equal weight to exact rare genes and the graph. The graph averages the physical and dependency layers. In ovarian cancer, pancreas and the rectal transfer, this recovered some of the loss from using the network alone. <b>Exact genes alone did better than the blend in all three.</b> Those patterns need fresh data before any rule changes.</p>
</section>
<section id="controls"><div class="tag">03 / Network specificity</div>
<h2>How often could relabelled networks do as well?</h2>
<p>Each of 19 controls rearranged gene labels within groups having the same number of links, separately in the two networks. We refitted the fixed graph model for every draw. Fewer controls matching the original favours the original gene assignments.</p>
<div class="card">{controls(data)}
<p class="note">The controls preserve each layer’s structure, edge weights and unweighted degrees. They can change the total weight attached to a gene and which links coincide across layers. The bars show counts out of 19. These controls apply only to the fixed two-layer graph. They do not evaluate the adaptive selector or the exact-gene and physical-network blend.</p></div>
<p>Colon came closest to separating from these controls, yet the adaptive selector lost seven points against the reference. This is the difference between a fixed model looking promising in hindsight and being able to choose it reliably on new sites.</p>
</section>
<section id="external"><div class="tag">04 / TCGA → CPTAC-3</div>
<h2>Lung and pancreas in a separate research programme</h2>
<p>We chose a recipe for each disease on TCGA, fitted it using the full TCGA source and scored CPTAC-3 profiles with their labels masked. The two selectors chose the same recipe within each disease. Neither chose a network. The fixed graph comparisons below are exploratory. These two studies do not test the prostate result.</p>
<div class="pair" style="margin:18px 0">{targets(data)}</div>
<p>On CPTAC-3 pancreatic data the fixed graph gained 167 ranking points over baseline, reversing the TCGA pattern. The interval includes zero. Unpropagated pathways scored {auc(data["external"]["PAAD"], "path")}, beating the graph by {data["external"]["PAAD"]["models"]["path"]["points"] - data["external"]["PAAD"]["models"]["graph"]["points"]:g} points. A gain over baseline alone cannot establish that network propagation helped. Choosing a different model now would reuse the test cases.</p>
<p class="notes">Both tests compare pathological N1–3 with N0. These public tables lack usable collection-site codes, so we compared all positive–negative pairs within each disease. We resampled people separately by class 10,000 times. Pooled scores and intervals cannot be compared directly with within-site estimates. The lung subset has a narrower morphology definition, prior treatment could not be matched per case and no cross-programme person linkage was performed.</p>
</section>
<section id="scores"><div class="tag">05 / Audit tables</div><h2>Inspect every fixed recipe</h2>
<p class="note">Expand a study for its outcome definition and all 13 candidates. Figures are rounded independently. The source package also includes the full comparison and selection tables.</p>
{full_scores(data)}
</section>
<section><h2>How far do these results travel?</h2>
<p>These retrospective analyses use different recorded outcomes across diseases. We did not combine them into a single score. The design was informed by earlier results. There is no adjustment for multiple comparisons, no prospective validation and no test of clinical utility.</p>
<p><b>Next test.</b> Freeze the baseline, exact-gene model, physical network and exact-gene plus physical-network blend before evaluating prostate cancer in a separate, previously unused study with compatible grading and site information. Report the result even if the apparent benefit disappears.</p></section>
</main><footer><div>Gene Dock V3.4 · Frozen V3.3 results · Offline research report · TCGA and CPTAC-3 via UCSC Xena GDC · STRING, Reactome and DepMap. See NOTICE.md and docs/ADAPTIVE.md in the source package for attribution, selection rules and reproduction instructions. No diagnostic or treatment use.</div></footer></body></html>
"""
