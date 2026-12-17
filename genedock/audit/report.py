"""Standalone V3.7 record audit. Read aggregate snapshots only. No scripts or remote assets."""

from ..robustness.report import ENDPOINTS, TITLES
from ..robustness.results import frozen as scores
from ..series.report import table
from ..shift.results import frozen as site_results
from . import GROUPS, RUNS, STAGES


RUN_LABELS = {
    "original": "Original records", "held_out": "Change test records",
    "refitted": "Change both, refit", "reselected": "Change both, reselect",
}
SECTIONS = {"all": "All sites", "largest": "Largest site", "others": "Other sites"}
LABELS = {"classified":"Classifiable outcome", "matched":"Matched record",
          "mapped":"Mapped gene present", "mixed":"Common and rare hits", "scored":"Contributed to scoring"}


def signed(x, digits=5):
    return (f"{x:+,.{digits}f}" if x else f"{0:.{digits}f}").replace("-", "−")


def net(row):
    return row["points"]["adaptive"] - row["points"]["reference"]


def panel(data, group):
    rows = [data["runs"][k][group] for k in RUNS]
    original = rows[0]
    bars, cells = [], []
    for name, r in zip(RUNS, rows, strict=True):
        v = net(r)
        change = r["adaptive_minus_reference"]
        left = 50 - max(0,-change)*400
        width = abs(change)*400
        hue = "loss" if change < 0 else "gain"
        bars.append(f'<div class="bar"><span>{RUN_LABELS[name]}</span>'
                    f'<div class="track" aria-hidden="true"><i class="{hue}" '
                    f'style="left:{left:.3f}%;width:{width:.3f}%"></i></div>'
                    f'<strong>{signed(change)}</strong><b>{signed(v,0)} pts</b></div>')
        cells.append([RUN_LABELS[name],*(f'{r["auroc"][m]:.5f}' for m in ("adaptive","reference","anchor")),
                      signed(change),signed(r["adaptive_minus_anchor"])])
    grid = table(["Run","Adaptive","Reference","Baseline","Δ vs Reference","Δ vs baseline"],
                 cells,"AUROC and changes for " + SECTIONS[group])
    def change(model):
        return signed(rows[-1]["points"][model] - original["points"][model], 0)
    return f"""<section class="group" id="view-{group}" aria-label="{SECTIONS[group]}">
<h3>{SECTIONS[group]} · {original['people']:,} people · {original['pairs']:,} pairs</h3>
<p>{original['pairs_with_dual']:,} pairs ({original['pairs_with_dual']/original['pairs']:.1%}) included at least one person
with two records. The same pairs contributed to every row.</p>
<div class="scale" aria-hidden="true"><span>Δ AUROC</span><div><span>−0.125</span><span>0</span><span>+0.125</span></div><span></span><span></span></div>
{''.join(bars)}
<p class="annotation">From the original to full reselection, Adaptive changed by <b>{change('adaptive')} points</b>
and Reference by <b>{change('reference')} points</b>. The net difference went from
<b>{signed(net(original),0)}</b> to <b>{signed(net(rows[-1]),0)}</b>.</p>
{grid}</section>"""


def study_cards():
    result = []
    for code, r in scores().items():
        d = r["differences"]["adaptive_reference"]
        diag = r["diagnostics"]["reference"]
        sites = r["sites"]
        if r["status"] == "fallback_only":
            status = "Selection unavailable"
            note = "All pairs used the fixed baseline. Only the fixed models can be assessed."
            value, difference, interval = "Unavailable", "—", "—"
        else:
            value = f'{r["models"]["adaptive"]["auc"]:.5f} / {r["models"]["reference"]["auc"]:.5f}'
            difference = signed(d["delta"])
            if sites is None:
                status = "Pooled transfer"
                note = ("One model choice per rule on the source cohort. The rules selected the same model. "
                        "No comparable target site codes or site interval are available.")
                interval = "Unavailable"
            else:
                interval = " to ".join(signed(x) for x in d["fixed"])
                if code == "COAD_READ":
                    status = "Transfer by site"
                    note = "One decision per rule on the colon cohort applies across all rectal scoring sites."
                else:
                    status = "Within study"
                    note = (f'The two rules chose different models at {diag["tested_decisions"]} of {sites} scoring sites '
                            f'({diag["tested_pairs"]:,} pairs). Adaptive gained at {diag["better"]}, '
                            f'lost at {diag["worse"]} and tied at {diag["even"]} of those sites.')
        facts = [
            ("People · pairs",f'{r["people"]:,} · {r["pairs"]:,}'),
            ("Scoring sites",str(sites) if sites else "Unavailable"),
            ("Pairs supporting selection",f'{r["supported_pairs"]:,} / {r["pairs"]:,}'),
            ("Adaptive / Reference",value),
            ("Fixed baseline",f'{r["models"]["anchor"]["auc"]:.5f}'),
            ("Δ AUROC",difference),("95% interval",interval),
        ]
        listing = ''.join(f'<div><dt>{x}</dt><dd>{v}</dd></div>' for x,v in facts)
        result.append(f'<article><div class="eyebrow">{status}</div><h3>{TITLES[code]}</h3>'
                      f'<p>{ENDPOINTS[code]}</p><dl>{listing}</dl><p>{note}</p></article>')
    return ''.join(result)


def html(data):
    intake, runs, common = data["intake"], data["runs"], data["common"]
    first, last = runs["original"]["all"], runs["reselected"]["all"]
    flow = [[LABELS[k], *(f'{data["stages"][k][q]:,}' for q in
            ("people","positive","negative","sites","sites_with_both_labels"))] for k in STAGES]
    flow_table = table(["Cohort stage","People","Stage IV","Stages I–III","Sites","Sites with both outcomes"],flow,
                       "Ovarian cohort by outcome and stage of inclusion")
    reasons = [("No participant match in either mutation identifier field","absent_from_sample_and_barcode"),
               ("Matching sample with blank tumour barcode, gene and effect","blank_tag_gene_effect"),
               ("Record for a different specimen type only","other_specimen_type_only")]
    reason_list = "".join(f'<li><strong>{intake[k]}</strong>{t}</li>' for t,k in reasons)
    fields = site_results()["OV"]["associations"]["adaptive_reference"]
    choices = data["choice_changes"]
    controls = ''.join(f'<input name="group" type="radio" id="{g}" value="{g}"'
                       +(' checked' if g=='all' else '')+f'><label for="{g}">{SECTIONS[g]}</label>'
                       for g in GROUPS)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; form-action 'none'; base-uri 'none'">
<title>Gene Dock V3.7 | Record choice and ranking stability</title>
<style>{STYLE}</style></head>
<body><header><div class="wrap"><div class="brand"><b>GENE DOCK &nbsp; / &nbsp; V3.7</b><span>RESEARCH REPORT</span></div>
<div class="hero"><div><p class="eyebrow">TCGA · Serous ovarian cancers</p>
<h1>How much does the record choice matter?</h1>
<p>For {intake['dual_aliquot']} people, the data contained two eligible tumour records. Using the other record
and repeating model selection doubled Adaptive’s deficit against Reference on the same {common['pairs']:,} pairs.</p></div>
<div class="score"><p class="eyebrow">Adaptive minus Reference</p><div class="big">{signed(net(first),0)} <span>→</span> {signed(net(last),0)}</div>
<p>Ranking points · original to full reselection</p><div class="line"></div>
<p>Change in AUROC<br><b>{signed(first['adaptive_minus_reference'])} to {signed(last['adaptive_minus_reference'])}</b></p></div></div>
</div></header>
<nav aria-label="Report sections"><div class="wrap"><a href="#compare">Record comparison</a>
<a href="#intake">Who contributed</a><a href="#context">Eight studies</a><a href="#limits">Interpretation</a></div></nav>
<main class="wrap">
<section id="compare"><p class="eyebrow">01 &nbsp; / &nbsp; Sensitivity analysis</p>
<h2>What changed across the four runs?</h2>
<p>A model earns one point when it ranks a recorded stage IV case above a stage I–III case from the same site. A tie earns half a point.
AUROC is the share of possible points earned. A person can appear in multiple pairs.</p>
<p>Adaptive can choose among 13 models. Reference chooses among four without network propagation.
The fixed baseline uses common changes and hit counts. A negative difference favours Reference in this chart.</p>
<fieldset><legend>Compare scoring sites</legend>{controls}
{''.join(panel(data,g) for g in GROUPS)}</fieldset>
<details open><summary>How to read the four runs</summary>
<ol><li><b>Original records.</b> Use the first eligible barcode in text order, following the frozen benchmark.</li>
<li><b>Change test records.</b> Switch to the other eligible record for held-out people only, keeping training data and chosen models fixed.</li>
<li><b>Change both, refit.</b> Switch training and test records. Refit coefficients using each site’s original model choices.</li>
<li><b>Change both, reselect.</b> Also repeat model selection on the training sites. Adaptive changed its choice
at {choices['adaptive']['sites']} sites and Reference at {choices['reference']['sites']} of {common['sites']}.</li></ol></details>
<p class="note">This retrospective test measures sensitivity. The result does not show which sample is more representative or why sites differ. The original benchmark remains the primary record.</p>
</section>
<section id="intake"><p class="eyebrow">02 &nbsp; / &nbsp; Record matching</p>
<h2>Who reached the comparison?</h2>
<p>Of {data['allowed']:,} people who passed the initial study filters, {data['allowed']-intake['known']} lacked a classifiable outcome.
A usable mutation record was available for {intake['matched']} of the {intake['known']} remaining people.</p>
{flow_table}
<p>All matched people had at least one mapped gene. A mixed profile has both common and rare hits under the training rules.
Only people with an opposite-outcome partner at the same site contributed to scoring.</p>
<div class="two"><article><h3>{intake['unmatched']} unmatched people</h3>
<ul class="counts">{reason_list}</ul><p>These file states cannot establish whether a sample was sequenced or why a record is absent.</p></article>
<article><h3>{intake['dual_aliquot']} matched people with two records</h3>
<p>Both records were eligible under the existing specimen rules. All {intake['changed_mapped_gene_set']} had different sets of mapped genes between aliquots, or sample portions.</p>
<p><b>{first['dual_people']} of {common['people']} scored people</b> had two records. They contributed to {first['pairs_with_dual']:,} pairs. They form a separate group from the unmatched people.</p>
<p>The alternative rule changed mixed-profile eligibility for {common['changed_mixed_status']} people.</p></article></div></section>
<section id="context"><p class="eyebrow">03 &nbsp; / &nbsp; Frozen V3.5 and V3.6 results</p>
<h2>What do the original studies support?</h2>
<p>Each card compares Adaptive with Reference. The first outcome listed is the positive class. The difference and interval concern pair-weighted AUROC.
Intervals resample sites with predictions held fixed. They exclude uncertainty from refitting, choosing models and choosing records.</p>
<p class="note"><b>Ovarian example.</b> The rules picked different models at just three of 13 scoring sites.
The rank correlation for the gap in unclassified outcome rates was {signed(fields['missing_outcome']['rho'],3)}.
For the gap in missing mutation matches it was {signed(fields['missing_calls']['rho'],3)}. Ten sites had to tie because they used the same model. Treat both correlations as exploratory.</p>
<details><summary>When does a baseline result count as selection?</summary>
<p>Selection is supported when the training sites contain enough information to compare models.
A selector may then deliberately choose the baseline. If those checks fail, both rules fall back to the baseline.</p>
<p>With partial fallback, the overall scores combine supported pairs and pairs that used fallback.
If every pair required fallback, selector comparisons are unavailable. A zero difference in that situation would give no evidence of equal performance.</p></details>
<div class="two cards">{study_cards()}</div>
</section>
<section id="limits"><p class="eyebrow">04 &nbsp; / &nbsp; What to do next</p><h2>Keep the default fixed</h2>
<p>Agree a specimen rule before scoring, preserve the import history and review losses by outcome.
The record comparison reused earlier data. No independent prostate cohort was scored. The ordinary four-model workflow remains unchanged.</p>
<details><summary>Checks available in the V3.7 source package</summary>
<p><code>python -B -m genedock.audit verify</code> checks this report and the aggregate tables. It does not fit models.</p>
<p><code>python -B -m genedock check-setup</code> lists local prerequisites. For an exploratory cohort use the method-specific study check before fitting.
Keep generated receipts and site breakdowns private.</p></details>
</section></main>
<footer><div class="wrap">Gene Dock V3.7 &nbsp; · &nbsp; Retrospective research only. No individual prediction or treatment guidance.</div></footer>
</body></html>
"""

STYLE = """
*{box-sizing:border-box}
:root{--ink:#142f37;--teal:#06675c;--line:#cedbd8;--mint:#a4ebd4;--coral:#aa4530}
body{margin:0;color:var(--ink);background:#f2f6f4;font:16px/1.53 system-ui,sans-serif;font-variant-numeric:tabular-nums}
.wrap{max-width:1130px;margin:auto;padding:0 30px}
h1,h2,h3,p,fieldset,dl{margin:0}h1,h2,h3{line-height:1.16;letter-spacing:-.032em}
p{max-width:85ch}p+p,li+li{margin-top:10px}
header,footer{background:#102f39;color:white}header{padding:23px 0 44px}
.brand,nav .wrap{display:flex;justify-content:space-between;flex-wrap:wrap;gap:5px 18px}
.eyebrow,.brand,legend{font-size:.775rem;letter-spacing:.11em;text-transform:uppercase;font-weight:720;color:var(--teal)}
header .eyebrow,.brand{color:var(--mint)}
.brand{padding-bottom:18px;border-bottom:1px solid #3e5b63}
.hero{display:grid;grid-template-columns:1.65fr 1fr;gap:42px;margin-top:37px;align-items:center}
h1{font-size:clamp(2rem,4.6vw,3.13rem);margin:12px 0 17px;max-width:21ch}
h1+p,.score p:not(.eyebrow){color:#e0ebe9}
.score{border-radius:17px;background:#1a424b;padding:25px 28px;font-size:.94rem}
.big{font-weight:690;letter-spacing:-.06em;font-size:clamp(2rem,4.3vw,3rem);line-height:1.12;margin:13px 0 9px}
.big span{color:#9bdacb}.score b{font-size:1.12rem;color:white}.line{height:1px;background:#46676b;margin:15px 0}
nav{background:white;border-bottom:1px solid var(--line)}
nav .wrap{justify-content:flex-start;gap:0 29px}a{color:var(--teal);text-underline-offset:4px;text-decoration-thickness:1px;padding:15px 0;font-weight:630;font-size:.92rem}
a:hover{color:#0e4541}a:focus-visible,input:focus-visible+label,summary:focus-visible,.scroll:focus-visible{outline:3px solid #c67a27;outline-offset:3px}
main>section{margin:26px 0 36px;scroll-margin-top:15px}
h2{font-size:clamp(1.4rem,3.05vw,2rem);margin:6px 0 13px}
fieldset,.two article,details,.note{background:white;border-radius:14px;border:1px solid var(--line)}
fieldset{margin-top:33px;padding:16px 24px 24px;min-inline-size:0}
legend{padding:0 8px;background:#f2f6f4;border-radius:4px}
input{position:absolute;opacity:0;width:1px;height:1px}
label{display:inline-block;border-radius:8px;padding:8px 18px;font-size:.97rem;margin:0 7px 6px 0;background:#edf2f1;font-weight:640;cursor:pointer}
label:hover{box-shadow:inset 0 0 0 1px var(--teal)}
input:checked+label{background:var(--teal);color:white}
.group{display:none;margin-top:19px}
#all:checked~#view-all,#largest:checked~#view-largest,#others:checked~#view-others{display:block}
h3{font-size:1.23rem;margin:0 0 8px}
.group p,.note,article p,details{font-size:.94rem}
.bar,.scale{display:grid;grid-template-columns:222px 1fr 94px 88px;align-items:center;text-align:right;gap:12px;font-size:.94rem}
.bar{padding:11px 0;border-top:1px solid #e6edeb}
.bar span:first-child,.scale span:first-child{text-align:left;font-weight:600}
.scale{margin-top:21px;margin-bottom:6px;font-size:.8rem;color:#435e64}
.scale div{display:flex;justify-content:space-between}
.track{position:relative;background:#eff3f4;height:18px;border-radius:4px}
.track:after{content:'';position:absolute;width:1px;background:#63777b;left:50%;height:26px;top:-4px}
.track i{display:block;position:absolute;height:100%;min-width:1px;border-radius:3px}
.loss{background:#c15c3c}.gain{background:var(--teal)}
.annotation,.note{padding:15px 19px;margin:19px 0;background:#e6f3ee;max-width:none;border-radius:8px}
.note{border-left:4px solid var(--teal)}
details{padding:14px 21px;margin:15px 0}summary{color:var(--teal);font-weight:680;cursor:pointer}
details p,ol{margin:12px 0 0}ol{padding-left:22px}code{overflow-wrap:anywhere}
.scroll{overflow:auto;margin-top:17px}
table{width:100%;border-spacing:0;font-size:.92rem;line-height:1.4}
th,td{white-space:nowrap;padding:11px 13px;text-align:right;border-bottom:1px solid var(--line)}
th:first-child{text-align:left;position:sticky;left:0;background:#f4f8f6}
thead th,thead th:first-child{font-size:.84rem;color:white;background:#21434c}
tbody td{background:white}.scroll+p{margin-top:13px}
.two{display:grid;grid-template-columns:1fr 1fr;gap:16px;margin:17px 0}.two article{padding:22px}
.counts{padding:0}.counts li{display:flex;align-items:baseline;gap:9px;font-size:.95rem}
.counts strong{display:block;min-width:39px;font-size:1.2rem;color:var(--teal)}
.cards h3{margin-top:6px}.cards article{min-width:0}dl{margin:15px 0}
dl div{display:flex;gap:3px 12px;justify-content:space-between;flex-wrap:wrap;border-bottom:1px solid #d9e6e1;padding:6px 0;font-size:.93rem}
dd{margin:0;font-weight:650}dt{color:#345559}footer{padding:22px 0;font-size:.89rem}
@media(max-width:840px){
 .hero{grid-template-columns:1fr;gap:20px}.score{padding:19px 22px}.line{margin:9px 0}.big{margin:8px 0}
 .two{grid-template-columns:1fr}.bar,.scale{grid-template-columns:174px 1fr 85px 74px;font-size:.84rem}
 .scale{font-size:.77rem}.wrap{padding:0 19px}header{padding:18px 0 24px}.hero{margin-top:22px}
}
@media(max-width:640px){
 .wrap{padding:0 14px}fieldset{padding:12px 13px 17px}.eyebrow,.brand,legend{font-size:.69rem}
 h1{font-size:2rem}nav .wrap{gap:0 15px}a{font-size:.84rem;padding:6px 0}nav{padding:6px 0}
 label{padding:8px 11px;font-size:.88rem;margin:0 3px 4px 0}.two article,details,.note,.annotation{padding:14px}
 .bar{grid-template-columns:1fr auto auto;gap:7px;font-size:.82rem}.bar span:first-child{grid-column:1/4}
 .bar .track{grid-column:1}.bar b{min-width:59px}.scale{display:none}
 .group p{margin-bottom:13px}th,td{padding:9px 7px;font-size:.82rem}th:first-child{white-space:normal;min-width:92px;max-width:135px}
 .scroll{border-right:1px solid #a4bbb6}dd{overflow-wrap:anywhere}
}
@media print{
 body{font-size:10pt;background:white}header,footer,.score{background:white;color:#142f37;padding:0}
 header .eyebrow,.brand,.score p:not(.eyebrow),.score b,h1+p{color:#142f37}.hero{display:block}
 nav,fieldset input,fieldset label,.scale,.bar{display:none}.group{display:block;break-inside:avoid}
 .wrap,fieldset{padding:0}.scroll{overflow:visible}th,td,thead th{padding:4px;font-size:8pt;white-space:normal}
 th:first-child{position:static}thead th,thead th:first-child{background:#e8eeec;color:#102f39}
 .two{display:block}article{break-inside:avoid;margin-top:12px}
}
"""
