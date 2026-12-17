"""Offline comparison explorer. All figures and tables are aggregate data."""

from ..series.report import CSS as BASE_STYLE, fmt, table
from . import CODES

LABEL = {"LUAD": "Lung", "COAD": "Colon", "PRAD": "Prostate",
         "OV": "Ovary", "PAAD": "Pancreas", "COAD_READ": "Colon → rectum"}
ENDPOINT = {"LUAD": "Lung adenocarcinoma · pathological N category",
            "COAD": "Colon adenocarcinoma · pathological N category",
            "PRAD": "Prostate adenocarcinoma · Gleason pattern sum",
            "OV": "Serous ovarian cancers · FIGO stage",
            "PAAD": "Pancreatic ductal subset · pathological N category",
            "COAD_READ": "Colon training, rectal testing · pathological N category"}
READING = {
    "LUAD": "The network more than recovered the 5 points lost by using pathways alone. "
            "The physical layer scored higher alone than the combined network. The refit interval still includes zero.",
    "COAD": "Pathway features account for 53 of the 59 extra points. Propagation contributed another 6. "
            "One collection site supplied nearly three quarters of the pairs.",
    "PRAD": "The two layers moved in different directions. The physical layer added 38 points above baseline "
            "and the dependency layer lost 19. Combining them gained only 3.",
    "OV": "Pathways alone lost 97 points. Propagation lost another 27. The second step changes sign "
          "with equal site weighting. The full model still trails the baseline under both weightings.",
    "PAAD": "Pathways alone lost 21 points. Propagation recovered one. Giving sites equal weight changes that "
            "small recovery to a loss. Only 7 of 23 site deletions allowed the full analysis.",
    "COAD_READ": "Both steps lost points on the rectal cases. The loss from propagation remains with equal site "
                 "weights and when any one site is omitted from scoring. One site supplied 81.6% of the pairs.",
}


def signed(value):
    return f"{value:+g}".replace("-", "−") if value else "0"


def interval(values):
    return " to ".join(map(fmt, values))


def points(row, arm):
    return row["models"][arm]["points"]


def focus(code, data, previous):
    r = data[code]
    sample = previous[code]["result"]["sample"]
    d = r["differences"]["propagation"]
    cards = []
    before = None
    for arm, title in (("anchor", "Baseline"), ("path", "+ rare pathways"), ("graph", "+ propagation")):
        pts = points(r, arm)
        change = "Reference"
        if before is not None:
            delta = pts - before
            change = signed(delta) + (" point" if abs(delta) == 1 else " points")
        sign = "neg" if before is not None and pts < before else "pos"
        before = pts
        cards.append(f"""<div class="step"><span>{title}</span><strong>{pts:,.0f}</strong>
            <span class="{sign}">{change}</span><small>AUROC {r['models'][arm]['auc']:.4f}</small></div>""")
    support = r["refit"]
    if support and support["interval"]:
        caution = (f"Approximate 95% interval after refitting with each site removed "
                   f"<b>{interval(support['interval'])}</b>.")
    elif support:
        caution = "Insufficient support for a full refit interval."
    else:
        caution = "This project was used for testing only. No target-site refits were run."
    return f"""<article class="panel p{code}"><h3>{ENDPOINT[code]}</h3>
      <p class="note">{sample['paired_people']:,} people · {sample['pairs']:,} possible points ·
      {sample['informative_sites']} informative sites</p>
      <div class="steps">{''.join(cards)}</div>
      <p>{READING[code]}</p>
      <p class="note">Compared with pathways alone, propagation gained {d['gained']:g} and lost
      {d['lost']:g} ranking points. {caution}</p></article>"""


def chart(data):
    rows = []
    for code in CODES:
        cmp = data[code]["differences"]["propagation"]
        first, second = cmp["delta"], cmp["equal"]
        x, y = 50 + first * 625, 50 + second * 625
        cls = " transfer" if code == "COAD_READ" else ""
        rows.append(f"""<div class="plot{cls}"><strong>{LABEL[code]}</strong>
        <div class="track" aria-hidden="true">
        <span style="left:{min(x,y):.4f}%;width:{abs(x-y):.4f}%"></span>
        <i style="left:{x:.4f}%"></i><b style="left:{y:.4f}%"></b></div>
        <div class="numbers"><b>{fmt(first)}</b><strong>{fmt(second)}</strong></div></div>""")
    return f"""<div class="legend"><b>● &nbsp; Each pair counts equally</b>
    <strong>◆ &nbsp; Each site counts equally</strong></div>
    <div class="plot labels"><span>Study</span><div class="ticks">
    <span>−0.08</span><span>−0.04</span><span>0</span><span>+0.04</span><span>+0.08</span>
    </div><div class="numbers"><b>Per pair</b><strong>Per site</strong></div></div>{''.join(rows)}"""


def detail(data, previous):
    arms, scores, dose, links, fit, robustness, extras, null, quality = [], [], [], [], [], [], [], [], []
    for code in CODES:
        r, name = data[code], LABEL[code]
        dif, c, s = r["differences"], r["coverage"], r["shuffle"]
        m = r["models"]
        arms.append([name] + [f'{m[key]["auc"]:.4f}' for key in
                    ("anchor", "direct", "genes", "path", "physical", "dependency", "graph", "hybrid")])
        scores.append([name] + [signed(dif[k]["gained"] - dif[k]["lost"]) for k in
                       ("fallback", "replace_genes", "propagation", "total")])
        dose.append([name] + [fmt(dif[k]["delta"]) for k in ("quarter_gain", "half_gain", "graph_gain")])
        links.append([name] + [fmt(dif[k]["delta"]) for k in ("direct_links", "path_links", "graph_links")])
        fit.append([name] + [signed(dif[k]["gained"] - dif[k]["lost"]) for k in
                    ("fit_shift", "seen_term", "unseen_term", "graph_gain")])
        primary, refit = dif["propagation"], r["refit"]
        refit_text = "Transfer only" if not refit else (
            interval(refit["interval"]) if refit["interval"] else "Incomplete")
        robustness.append([name, fmt(primary["delta"]), refit_text, interval(primary["fixed"]),
                           interval(primary["omit"]), f'{previous[code]["result"]["sample"]["maximum_share"]:.1%}'])
        extras.append([name, f'{c["top_share"]:.1%}', fmt(dif["graph_gain"]["delta"]),
                       fmt(dif["trim_gain"]["delta"]), fmt(primary["delta"]), fmt(dif["trim_propagation"]["delta"])])
        null.append([name, str(s["movable"]), f'{s["mean_moved"]:.1f}', fmt(s["observed"]),
                     fmt(s["median"]), interval([s["low"], s["high"]])])
        quality.append([name] + [f'{c[k]:.1%}' for k in ("novelty", "path_any", "exact_contact",
                                                          "path_contact", "graph_contact")])

    def group(title, body, fields, rows, tail=""):
        return (f'<details><summary>{title}</summary><div class="inside"><p>{body}</p>'
                + table(["Study", *fields], rows, title) + f'<p class="note">{tail}</p></div></details>')

    return "".join([
        group("How uncertain are the changes?",
              "Each row compares the graph with pathways alone. Refits remove a site, rebuild the features and fit the models again. "
              "The fixed 95% interval resamples sites 10,000 times with the original predictions. The omission range drops one site from scoring at a time.",
              ["Change", "Refit 95%", "Fixed 95%", "Omission range", "Largest site"], robustness,
              "All four complete refit intervals include zero. The largest site column gives its share of the pairs. "
              "An interval conditional on fixed predictions leaves out training uncertainty."),
        group("What changed between the direct and graph models?",
              "Start with the direct model. First remove the fallback that uses exact genes when both pathway profiles are empty. "
              "Then replace the remaining exact-gene component with pathway similarity. Finally propagate through the network. "
              "These stepwise changes in ranking points add up to the graph minus direct difference.",
              ["Remove fallback", "Replace exact genes", "Propagate", "Total"], scores,
              "The order matters. The full tables also apply propagation before removing the exact-gene component."),
        group("How did the separate network layers perform?",
              "All entries are within-site AUROCs. Each model starts with the same baseline. Direct blends exact genes with pathways and a fallback. "
              "The hybrid mixes exact-gene similarity and the combined graph equally.",
              ["Baseline", "Direct", "Genes", "Pathways", "Physical", "Dependency", "Graph", "Hybrid"], arms,
              "In prostate cancer, physical interactions added 38 ranking points and the dependency network lost 19 versus baseline. "
              "The two kernels are combined before fitting, so their changes do not add up."),
        group("Does reducing the network weight help?",
              "These changes compare each model with the baseline. Only the added graph similarity is scaled before refitting. "
              "The baseline stays at full weight and the ridge penalty stays at 10.",
              ["Quarter weight", "Half weight", "Full weight"], dose,
              "Quarter weight reduced the three largest losses, but all three remained below baseline. "
              "The same data informed the investigation, so these settings need a fresh test."),
        group("Do similarities between different people help?",
              "Each model is compared with a control retaining only the diagonal of its own added similarity matrix. "
              "The control keeps the change in self-similarity during fitting and eliminates added links between people.",
              ["Direct change", "Pathway change", "Graph change"], links,
              "In the ovarian, pancreatic and transfer analyses the graph continued to lose ground against this control."),
        group("Did the loss enter during fitting or scoring?",
              "First refit with the graph but score only the shared baseline terms. Then score the graph component with rare features seen in training. "
              "Finally restore previously unseen features and recompute similarity. Changes are in ranking points.",
              ["Refit alone", "Add seen", "Restore unseen", "Total vs baseline"], fit,
              "Restoring unseen features also changes the cosine normalisation. This sequence describes changes to the calculation, not causes of disease."),
        group("Were pathway matches missing?",
              "Unseen is the average fraction of rare hits absent in training. Pathway coverage counts paired people with a nonempty native pathway profile. "
              "The final three columns show the average fraction of training profiles with similarity above one trillionth.",
              ["Unseen", "Pathway coverage", "Gene contact", "Path contact", "Graph contact"], quality,
              "Even extremely weak similarities count here. Greater reach alone does not establish useful information."),
        group("Could one heavily altered training case explain the losses?",
              "For each split, remove the training profile with the most mapped hits only from the model fit. Keep feature definitions, scaling and evaluation pairs unchanged. "
              "Top share averages that profile’s share of training hits across paired people.",
              ["Top share", "Graph vs baseline", "After removal", "Graph vs path", "After removal"], extras,
              "This additional exploratory check was prompted by the coverage review. "
              "It tests influence on fitted coefficients while holding the input transformations fixed."),
        group("What happens if the extra score is reassigned?",
              "Keep each person’s shared score and shuffle only the extra graph score among paired people from the same site and rare-hit count band. "
              "Observed and shuffled changes are relative to the refitted shared terms. Movable counts people eligible to exchange scores.",
              ["Movable", "Mean moved", "Observed", "Shuffle median", "Central 95%"], null,
              "All observed changes fell inside the middle 95% of 999 reassignments. The bands are coarse. "
              "This is a descriptive check, with no randomisation of the network itself."),
    ])


CSS = """
header{background:#102f38;padding:23px 0 34px}header h1{font-size:clamp(2rem,4.4vw,3.12rem);margin:23px 0 12px}
header p{max-width:888px}main>section{margin:28px 0}
.insight{display:grid;grid-template-columns:1fr 1fr;gap:20px}
.insight div{padding:1px 16px;border-left:4px solid #007a6d}
.insight div+div{border-color:#bc6c32}.insight h2{font-size:1.26rem;margin-bottom:8px}
.insight p{font-size:.96rem}.insight b{font-variant-numeric:tabular-nums}
.panel{display:none}.panel h3{font-size:1.11rem;margin:17px 0 3px}
.steps{display:grid;grid-template-columns:1fr 1fr 1fr;gap:12px;margin:14px 0 17px}
.step{background:#eef4f2;border-radius:9px;display:flex;gap:3px;flex-direction:column;padding:12px 16px;font-variant-numeric:tabular-nums}
.step strong{font-size:1.9rem;line-height:1.15;letter-spacing:-.025em}.step span{font-size:.9rem;font-weight:650}
.pos{color:#006559}.neg{color:#9b4117}.step:first-child .pos{color:#4d656c}
.legend{display:flex;gap:20px;flex-wrap:wrap;font-size:.88rem;margin:18px 0 5px}
.legend b,.numbers b{color:#007164}.legend strong,.numbers strong{color:#99461d}
.numbers{display:grid;grid-template-columns:1fr 1fr;text-align:right;gap:8px}.numbers strong{font-size:inherit}
.plot{grid-template-columns:143px 1fr 179px;padding:6px 0}
.track{height:32px}.plot .track span{background:#91a6a4;height:2px}
.plot .track b{width:10px;height:10px;position:absolute;top:50%;transform:translate(-50%,-50%) rotate(45deg);
background:#b55220;box-shadow:0 0 0 1px white}
.plot .track i{background:#00796b;width:12px;height:12px}
.labels{font-size:.84rem}.plot .numbers strong{font-size:inherit}
details p,.foot{font-size:.94rem}footer{margin-top:32px}summary{padding:14px 17px}
@media(max-width:740px){
.insight{grid-template-columns:1fr;gap:14px}.insight div{padding:1px 12px}
.steps{gap:5px}.step{padding:10px 6px}.step span,.step small{font-size:.75rem}
.step span:first-child{min-height:2.8em;line-height:1.22}.step strong{font-size:1.53rem}
.plot{grid-template-columns:1fr auto}.plot .numbers{font-size:.85rem;gap:10px}
.labels .numbers{display:none}.legend{gap:6px 15px}.track{height:26px}
}
@media print{.panel{display:block!important;break-inside:avoid}.track b{print-color-adjust:exact}.insight{break-inside:avoid}}
"""


def html(data, previous):
    order = ("PAAD", "OV", "LUAD", "COAD", "PRAD", "COAD_READ")
    rules = ",".join(f"#s{k}:checked~.p{k}" for k in order) + "{display:block}"
    buttons = "".join(f'<input name="study" type="radio" id="s{k}" '
                      + ('checked' if k == order[0] else '') + f'><label for="s{k}">{LABEL[k]}</label>'
                      for k in order)
    panels = "".join(focus(k, data, previous) for k in order)
    total = sum(previous[k]["flow"]["eligible"] for k in CODES)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Gene Dock 3.2 · Understanding the graph results</title>
<style>{BASE_STYLE}{CSS}{rules}</style></head><body>
<header><div><div class="brand" style="padding:0"><b>Gene Dock &nbsp; / &nbsp; 3.2</b><b>TCGA · Research</b></div>
<h1>Where does the graph lose ground?</h1>
<p>We revisited {total:,} eligible cases from the same six projects. This time we separated
the effect of grouping rare gene changes into pathways from the effect of spreading their
signal across a network.</p></div></header>
<main>
<section class="insight"><div><h2>The largest losses start early</h2>
<p>In the pancreatic group the model lost <b>21 points</b> when it added pathway similarity,
then regained <b>one</b> after network propagation. In the ovarian group both steps lost points.</p></div>
<div><h2>The new comparison is uncertain</h2>
<p>Propagation improved four of six pair-weighted scores. Zero remained inside every
available refit interval. The evidence does not justify a general change to the default model.</p></div></section>
<section class="card">
<div class="tag">01 &nbsp; / &nbsp; Explore a study</div>
<h2>Follow the change in ranking points</h2>
<p>The baseline uses common changes and hit counts. The second model adds rare pathway similarity.
The third replaces it with similarity after network propagation. Each change is measured against
the previous step.</p>
{buttons}{panels}
<p class="hint">One correctly ordered pair of people with opposite labels at the same site earns a point.
Ties earn half. AUROC is the fraction of possible points earned. A person can contribute to many pairs.</p>
</section>
<section class="card"><div class="tag">02 &nbsp; / &nbsp; The network effect</div>
<h2>Do large sites change the answer?</h2>
<p>Each row shows the change in AUROC from pathways alone to the graph. Positive means better ranking.
The line connects two ways of weighting the same predictions.</p>
{chart(data)}
<p class="hint">The sign reverses in ovarian and pancreatic cancer. A small site with few pairs can have a large
effect when every site has the same weight. The last row is a separate test on rectal cases with training
on colon cases only. Its largest site supplied 81.6% of the pairs.</p></section>
<section><div class="tag">03 &nbsp; / &nbsp; Evidence and controls</div>
<h2>Test the competing explanations</h2>
<p class="note">Open a question for the underlying numbers. Scroll across wider tables on smaller screens.</p>
<div style="margin-top:16px">{detail(data, previous)}</div></section>
<section class="finding"><h2>What the results support</h2>
<p>Keep the baseline as the reference and compare any future network with the same pathway features
before propagation. In lung and prostate cancer, test the physical network separately in independent data.
For ovarian and pancreatic cancer, investigate the loss that is already present with unpropagated pathways.</p>
<p class="note">These checks use the same outcomes that prompted the investigation. The scores describe model
behaviour under the chosen representation, weighting and penalty. They cannot establish a biological cause,
a treatment effect or performance in a new population.</p></section></main>
<footer><div><b>Gene Dock 3.2 · Retrospective research only</b>
<p>Data generated by the TCGA Research Network, distributed by UCSC Xena from GDC releases 40.0 and 41.0.
Reference network from STRING, Reactome and DepMap. The source distribution contains the original benchmarks,
data checksums, diagnostic design, methods, credits and aggregate tables. This report works offline.</p>
</div></footer></body></html>
"""
