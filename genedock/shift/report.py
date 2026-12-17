"""Standalone V3.6 site comparison report. Only aggregate, checked data enter this page."""

from math import ceil

from ..robustness.report import CSS, ENDPOINTS, NAMES, TITLES
from ..series.report import table
from . import BANDS, COMPARISONS, METRICS, STUDIES


METRIC = {
    "median_hits": "Median mapped genes", "unmapped": "Unmapped share",
    "mixed": "Mixed profiles", "positive": "Positive outcomes",
    "missing_outcome": "Unclassified outcomes", "missing_calls": "Missing call matches",
    "age": "Mean age", "age_missing": "Missing age", "female": "Recorded female share",
}
ORDER = ("adaptive_reference", "adaptive_anchor", "genes_anchor", "gene_physical_genes")
NOTES = {
    "adaptive_reference": "Does letting the selector choose from 13 models improve on its four choices without network propagation?",
    "adaptive_anchor": "Does choosing among all 13 models improve on a fixed baseline of common changes and gene counts?",
    "genes_anchor": "Does adding exact rare gene identities improve on the fixed baseline?",
    "gene_physical_genes": "Does an equal blend of exact rare genes and physical network similarity improve on exact rare genes alone?",
}
SECTIONS = ("influence", "associations", "overlap")


STYLE = """
fieldset{margin:0;min-inline-size:0}legend{margin-bottom:7px}
label{padding:8px 13px;border-radius:9px;margin:0 5px 6px 0}
section[id]{scroll-margin-top:15px}section[id] h2{margin-bottom:8px}
.section-title{color:#075d55;font-weight:690;font-size:1rem;letter-spacing:0;margin:6px 0}
.switch{display:none}.plot{grid-template-columns:156px minmax(0,1fr) 185px}
.estimate{display:grid;grid-template-columns:1fr 1fr;gap:12px}
.estimate b{font-size:.91rem;white-space:nowrap}
.plot .track span{background:#759793;height:2px}
.track i{background:#007967;box-shadow:0 0 0 1.4px #fff}
.track em{position:absolute;top:50%;width:10px;height:10px;transform:translate(-50%,-50%) rotate(45deg);
background:#fff;border:2px solid #a24222}
.plot .track i.both{width:14px;height:14px}
.plot .track em.both{height:7px;width:7px;border:0}
.plot.axis .estimate{white-space:nowrap}.plot.na{color:#506469}
.plot.na .estimate{display:block;font-size:.85rem}
.markers{display:flex;gap:4px 20px;flex-wrap:wrap;color:#234850;font-size:.84rem;margin:11px 0 0}
.dot,.diamond,.rule{display:inline-block;margin-right:7px;vertical-align:middle}
.dot{border-radius:50%;background:#007967;width:11px;height:11px}
.diamond{width:10px;height:10px;border:2px solid #a24222;transform:rotate(45deg)}
.rule{width:23px;height:2px;background:#759793}
.heat{background:var(--shade);display:block;text-align:center;border-radius:4px;padding:7px 4px;
font-weight:650;font-size:.86rem;min-width:54px}
.matrix td{padding:3px 4px}.matrix thead th:not(:first-child){text-align:center}.matrix th{font-size:.81rem}
.signal{color:#7f321b}.warm{color:#874429}.cool{color:#075d55}


.split{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:5px}
.split span{position:relative;text-align:right;padding:6px 9px;z-index:0;border-radius:4px;
font-variant-numeric:tabular-nums;background:#f5f8f7}

.band{display:grid;grid-template-columns:155px 1fr;gap:10px;margin:5px 0;align-items:center;font-size:.86rem}
.heads .split span{color:#415c61;font-size:.81rem;font-weight:680;background:#fff}
.scroll{background:#fff;overscroll-behavior-inline:contain}
.jump{display:block;color:#155950;text-decoration:underline;margin-top:11px;font-size:.84rem;width:fit-content}
.wrap .duo article{border-top:3px solid #278477}
@media(max-width:755px){
.plot{grid-template-columns:1fr auto;gap:3px 4px;font-size:.84rem}
.plot .estimate{font-size:.79rem;gap:8px}.plot .estimate b{font-size:.82rem}
.plot.axis .estimate{display:none}
.plot.na{padding:10px 0}.plot.na .estimate{font-size:.76rem}
label{font-size:.82rem;padding:7px 9px}
.band{grid-template-columns:1fr;gap:2px;margin:10px 0}
.heads>b{display:none}.split span{padding:5px;font-size:.8rem}
.heads .split span{font-size:.76rem;background:#eaf3f1}
.matrix th{font-size:.75rem}.matrix th:first-child{white-space:normal;min-width:98px;max-width:98px}
td,th{font-size:.8rem;padding:8px}.inside th:first-child{max-width:123px;white-space:normal}
.markers{font-size:.79rem;gap:3px 12px}
}
@media(max-width:360px){
.plot .estimate b{font-size:.75rem}.plot{font-size:.8rem}
.plot .estimate{gap:4px}.wrap{padding:0 11px}
}
@media print{
.jump{display:none}.band{grid-template-columns:100px 1fr;margin:3px 0}
.matrix th:first-child{max-width:none}.matrix th,.heat{font-size:7pt}
.heat{min-width:0}.plot{grid-template-columns:115px 1fr 135px}.estimate b{font-size:8pt}
.plot .estimate{display:grid}.plot.na .estimate{display:block}
}
"""


def signed(x, digits=5):
    if x is None:
        return "—"
    if round(x, digits) == 0:
        return f"{0:.{digits}f}"
    return f"{x:+.{digits}f}".replace("-", "−")


def percent(x):
    return f"{x:.1%}" if x is not None else "—"


def label(key):
    a,b = COMPARISONS[key]
    return NAMES[a] + " − " + NAMES[b]


def unsupported(row, key):
    return row["status"] == "fallback_only" and COMPARISONS[key][0] == "adaptive"


def switcher():
    tabs, rules = [], []
    for key in ORDER:
        ids = " ".join(f"{s}-{key}" for s in SECTIONS)
        checked = " checked" if key == ORDER[0] else ""
        tabs.append(f'<input type="radio" name="comparison" id="{key}" aria-controls="{ids}"{checked}>'
                    f'<label for="{key}">{label(key)}</label>')
        rules.append(f"#{key}:checked~section .s-{key}" + "{display:block}")
    return "".join(tabs), "".join(rules)


def switch(section, key, content):
    return (f'<div id="{section}-{key}" class="switch s-{key}" role="region" aria-label="{label(key)}">'
            f'<h3 class="section-title">{label(key)}</h3>{content}</div>')


def location(x, limit):
    return 50 + 50*x/limit


def plot(code, row, key, limit):
    klass = " transfer" if code in ("COAD_READ", "CPTAC_LUAD") else ""
    if unsupported(row, key):
        return (f'<div class="plot na"><b>{TITLES[code]}</b><div class="unavailable">No supported pairs</div>'
                '<div class="estimate">Fallback only</div></div>')
    d = row["contrasts"][key]
    x, y = d["delta"], d["equal"]
    dot = location(x, limit)
    pieces = []
    same = y is not None and abs(x-y) < .025*limit
    if d["low"] is not None:
        left, right = location(d["low"], limit), location(d["high"], limit)
        pieces.append(f'<span style="left:{left:.6f}%;width:{right-left:.6f}%"></span>')
    mark = ' class="both"' if same else ""
    pieces.append(f'<i{mark} style="left:{dot:.6f}%"></i>')
    if y is not None:
        pieces.append(f'<em{mark} style="left:{location(y, limit):.6f}%"></em>')
    return (f'<div class="plot{klass}"><b>{TITLES[code]}</b><div class="track" aria-hidden="true">'
            f'{"".join(pieces)}</div><div class="estimate"><b class="cool">{signed(x)}</b>'
            f'<b class="warm">{signed(y)}</b></div></div>')


def influence(data, key):
    rows, values, flips = [], [.01], []
    for code in STUDIES:
        r = data[code]
        c = r["contrasts"][key]
        items = [TITLES[code], f'{r["pairs"]:,}', f'{r["largest_pairs"]:,}' if r["sites"] else "—"]
        if unsupported(r, key):
            items += ["—"] * 6
        else:
            values.extend(abs(c[k]) for k in ("delta","equal","low","high") if c[k] is not None)
            items.extend(signed(c[k]) for k in ("delta","equal","largest","rest","low","high"))
            if c["equal"] is not None and c["delta"] * c["equal"] < 0:
                flips.append(TITLES[code])
        rows.append(items)
    limit = ceil(max(values)*100)/100
    plots = "".join(plot(code,data[code],key,limit) for code in STUDIES)
    explain = ("Giving each scoring site equal weight reverses the sign for " + ", ".join(flips) + "."
               if flips else "Giving every site equal weight produced no strict sign reversal in the available comparisons.")
    columns = ["Study","Pairs","Largest site pairs","All pairs","Equal sites","Largest only",
               "Other sites","Omit min","Omit max"]
    content = f"""
<p>{NOTES[key]}</p>
<p class="markers"><span><i class="dot"></i>All pairs</span><span><i class="diamond"></i>Equal sites</span>
<span><i class="rule"></i>Omit one site at a time</span></p>
<div class="figure"><div class="plot axis"><span>Study</span>
<div class="ticks"><span>−{limit:.2f}</span><span>0</span><span>+{limit:.2f}</span></div>
<div class="estimate"><span>All pairs</span><span>Equal sites</span></div></div>{plots}</div>
<p class="insight"><b>{label(key)}</b> · {explain} Check the size of the change as well as its sign.</p>
<details><summary>Compare the largest site with all the other sites</summary><div class="inside">
<p class="note">All effects are changes in AUROC. The largest site supplied the most scored pairs.
“Other sites” combines the remaining pairs. The last two columns give the extremes after omitting each site’s scores in turn.</p>
{table(columns,rows,label(key)+" site sensitivity")}</div></details>"""
    return switch("influence",key,content)


def heat(v):
    rgb = "228,136,83" if v is not None and v < 0 else "49,174,153"
    shade = f"rgba({rgb},{.05+.48*abs(v):.3f})" if v is not None else "#f3f5f5"
    return f'<span class="heat" style="--shade:{shade}">{signed(v,2)}</span>'


def associations(data, key):
    sites = [code for code in STUDIES if data[code]["sites"] is not None]
    grid, detail, defined, negative, positive = [], [], 0, 0, 0
    for metric in METRICS:
        cells = [METRIC[metric]]
        for code in sites:
            r = data[code]
            a = r["associations"].get(key,{}).get(metric,{})
            value = a.get("rho") if not unsupported(r,key) else None
            cells.append(heat(value))
            if value is None:
                continue
            defined += 1
            if a["omissions"] == a["n"]:
                negative += value < 0 and a["high"] < 0
                positive += value > 0 and a["low"] > 0
            detail.append([TITLES[code], METRIC[metric], str(a["n"]), signed(value,4),
                           signed(a["low"],4), signed(a["high"],4), str(a["omissions"])])
        grid.append(cells)
    columns = ["Difference", *(TITLES[c] for c in sites)]
    heads = ["Study","Difference","Sites","Rank correlation","Omit min","Omit max","Defined omissions"]
    content = f"""
<p class="note">Each cell compares sites within one study. <b class="signal">Negative</b> means the first model
tended to lose ground as the gap grew. <b class="cool">Positive</b> means it tended to gain.
Darker shading indicates a stronger rank association.</p>
<div class="matrix">{table(columns,grid,label(key)+" correlations across sites")}</div>
<p class="note">On narrow screens, scroll sideways. A dash means too few sites, no variation or unsupported selection. CPTAC-3 records
lack comparable collection sites, so they are excluded here.</p>
<p class="insight">Of {defined} available correlations, {negative} stayed negative and {positive} stayed positive
in every site omission. These checks describe sensitivity. They do not establish cause or statistical significance.</p>
<details><summary>Check the number of sites and sensitivity of each correlation</summary><div class="inside">
<p class="note">Each omission removes one site and reranks the rest. The minimum and maximum cover defined omissions only.
The counts above require a defined result for every omission.</p>
{table(heads,detail,label(key)+" correlation detail")}</div></details>"""
    return switch("associations",key,content)


def overlap(data,key):
    first, second = COMPARISONS[key]
    compact, rows = [], []
    for code in STUDIES:
        r = data[code]
        cells = []
        for band in BANDS:
            group = r["strata"][band]
            n = group["pairs"]
            diff = group["points"][first] - group["points"][second]
            delta = diff/n if n and not unsupported(r,key) else None
            colour = "cool" if delta and delta>0 else "warm" if delta and delta<0 else ""
            cells.append(f'<span class="{colour}"><b>{signed(delta,4)}</b>'
                         f'<small>{n:,} {"pair" if n == 1 else "pairs"}</small></span>')
            rows.append([TITLES[code],band.title(),f'{n:,}',percent(n/r["pairs"]),
                         *(f'{group["points"][k]:g}' if delta is not None else "—" for k in (first,second)),
                         signed(delta)])
        compact.append(f'<div class="band"><b>{TITLES[code]}</b><div class="split">{"".join(cells)}</div></div>')
    columns = ["Study","Overlap","Pairs","Share",NAMES[first]+" points",NAMES[second]+" points","Δ AUROC"]
    group = data["OV"]["strata"]["both"]
    subset = group["points"][first] - group["points"][second]
    total = sum(x["points"][first] - x["points"][second] for x in data["OV"]["strata"].values())
    content = f"""
<p class="note">Changes in AUROC within each group of pairs. Positive favours the first method.
Small groups can move sharply with very few different rankings.</p>
<div class="band heads"><b>Study</b><div class="split"><span>Both</span><span>One</span><span>Neither</span></div></div>
{''.join(compact)}
<p class="insight"><b>Ovarian study</b> · {group['pairs']:,} of {data['OV']['pairs']:,} pairs fell in the
“both” group. The net change was {signed(subset,0)} points there and {signed(total-subset,0)}
points across the remaining pairs. With so little variation, this grouping has limited power to distinguish sites.</p>
<details><summary>View pair shares and ranking points</summary><div class="inside">
<p class="note">The three columns split all scored pairs within each study. A person may contribute to many pairs.
A dash indicates no pairs or unsupported selection.</p>
{table(columns,rows,label(key)+" rare gene overlap")}</div></details>"""
    return switch("overlap",key,content+decomposition(data,key))


def intake(data):
    intake_ov = data["OV"]["profiles"]["target"]
    unmatched = intake_ov["known"] - intake_ov["eligible"]
    fractions = [data[c]["profiles"]["target"]["unmapped"] for c in STUDIES]
    totals, profiles = [], []
    for code in STUDIES:
        r = data[code]
        for kind in ("target","source"):
            p = r["profiles"][kind]
            if p is None:
                continue
            name = TITLES[code]
            if r["profiles"]["source"]:
                name += " · " + ("training" if kind=="source" else "test")
            totals.append([name, f'{p["allowed"]:,}', f'{p["known"]:,}', percent(p["missing_outcome"]),
                           f'{p["eligible"]:,}', percent(p["missing_calls"]),
                           f'{r["people"]:,}' if kind=="target" else "—"])
            profiles.append([name, f'{p["age"]:.1f}' if p["age"] is not None else "—",
                             percent(p["age_missing"]), percent(p["female"]), percent(p["positive"]),
                             f'{p["median_hits"]:g}' if p["median_hits"] is not None else "—",
                             percent(p["unmapped"]), percent(p["mixed"])])
    a = table(["Study","Before outcome","Classified","Unclassified","Matched","No match","Scored"],
              totals,"Recorded outcome and matching")
    b = table(["Study","Mean age","Age missing","Female","Positive","Median genes","Unmapped","Mixed"],
              profiles,"Recorded case mix and mapping")
    return f"""<div class="duo">
<article><h3>Ovarian study · record matching</h3>
<strong>{unmatched:,} of {intake_ov['known']:,} cases</strong>
<p>These people had a classifiable outcome but no matching mutation record under the study rules.
That left {intake_ov['eligible']:,} eligible people, of whom {data["OV"]["people"]:,} contributed scored pairs.</p></article>
<article><h3>Eight studies · mapping after matching</h3>
<strong>{percent(min(fractions))} to {percent(max(fractions))} unmapped</strong>
<p>Across the study cohorts, this fraction of coding gene hits did not map to the reference.
Record matching counts people and gene mapping counts hits. Neither establishes why a ranking changed.</p></article></div>
<details><summary>Which records reached scoring?</summary><div class="inside">
<p class="note">Unclassified is the share of otherwise allowed cases without a usable outcome.
No match is the share of classified cases without a matching call record under the study rules.
Scored counts people contributing at least one pair. Training cohorts can recur in more than one study.</p>{a}
</div></details>
<details><summary>Compare case mix and gene representation</summary><div class="inside">
<p class="note">Age is in years at earliest diagnosis, averaged over reported values. Female is the share
among the two recorded gender categories. Positive means the first outcome listed below.
Gene counts measure mapped coding genes per eligible person. Unmapped is the share of coding gene
hits without a match. Mixed profiles include both common and rare changes under the training definition.</p>{b}
</div></details>"""


def decomposition(data,key):
    rows = []
    for code in STUDIES:
        r = data[code]
        if r["sites"] is None:
            continue
        d = r["contrasts"][key]
        if unsupported(r,key):
            cols = ["—"]*3
        else:
            cols = [signed(d["largest"] - d["rest"]), signed(d["composition"]), signed(d["within"])]
        rows.append([TITLES[code],*cols])
    titles = ["Study","Largest minus rest","Pair mix","Within groups"]
    ov = data["OV"]
    other = ov["pairs"] - ov["strata"]["both"]["pairs"]
    smallest = min(ov["largest_pairs"], ov["pairs"]-ov["largest_pairs"])
    bound = ceil(2*other*100_000/smallest)/100_000
    site = ov["contrasts"][key]
    gap = abs(site["largest"] - site["rest"])
    result = ("This grouping alone cannot account for the full gap." if bound < gap else
              "The bound alone cannot rule out a contribution this large.")
    c = data["PRAD"]["contrasts"][key]
    message = (f'For prostate, the pair mix contributed {signed(c["composition"])} and the difference '
               f'within groups contributed {signed(c["within"])} to the largest-site gap of '
               f'{signed(c["largest"] - c["rest"])}.')
    return f"""<details><summary>Separate pair mix from performance within groups</summary><div class="inside">
<p class="note">For {label(key)}, the first number compares the largest site's AUROC change with the
change on all other sites combined. The two components sum to that gap before rounding.
Pair mix measures changes in the proportions of the three groups at their average performance.
Within groups measures changes in performance at the average group proportions.
The colon and ovarian studies lack at least one group on one side, so their gaps cannot be split.
A dash means unavailable. The split is descriptive.</p><p>{message}</p>
{table(titles,rows,label(key)+" gap decomposition")}</div></details>
<p class="note"><b>How much could the ovarian pair mix explain?</b> The absolute difference
between the largest site and all other sites for {label(key)} was <b>{gap:.5f}</b> AUROC.
Only {other:,} pairs were outside “both”. Even if all fell on the smaller side ({smallest:,} pairs),
the mix contribution in the split above is bounded by
2 × {other:,} / {smallest:,} = <b>{bound:.5f}</b> rounded up, since a group's change can range
from −1 to +1. {result} This limit applies only to these three groups. Other coverage differences
and causes remain unresolved.</p>"""


def highlights(data):
    ov = data["OV"]
    c = ov["contrasts"]["adaptive_reference"]
    main = round(c["largest"] * ov["largest_pairs"] * 2) / 2
    rest = round(c["rest"] * (ov["pairs"] - ov["largest_pairs"]) * 2) / 2
    colon = data["COAD"]
    effect = colon["contrasts"]["adaptive_anchor"]
    return f"""<div class="duo">
<article><h3>Ovary · Adaptive vs Reference</h3>
<strong>{signed(main,0)} points at one site, +{rest:g} elsewhere</strong>
<p>One site supplied {ov["largest_pairs"]:,} of {ov["pairs"]:,} pairs. The overall loss of
{abs(main+rest):g} points masks a small gain across the other sites combined.</p></article>
<article><h3>Colon · Adaptive vs baseline</h3>
<strong>{percent(colon['largest_pairs']/colon['pairs'])} of pairs at one site</strong>
<p>Here the two approaches tied at the largest site. Across the other sites Adaptive changed
AUROC by {signed(effect['rest'])}, compared with {signed(effect['delta'])} across all pairs.</p></article>
</div>"""


def rare_intro(data):
    ov = data["OV"]
    rows = []
    for code in STUDIES:
        row = data[code]
        any_count = row["any_shared_pairs"]
        half_count = row["strata"]["both"]["pairs"]
        rows.append([TITLES[code], f'{row["pairs"]:,}', f'{any_count:,}',
                     percent(any_count/row["pairs"]), f'{half_count:,}', percent(half_count/row["pairs"])])
    columns = ["Study","Pairs","Both with any","Share","Both with half or more","Share"]
    return f"""<p>We first asked whether each person had at least one rare gene hit in a gene observed
in training. Both people met that test in {ov["any_shared_pairs"]:,} of {ov["pairs"]:,} ovarian pairs.</p>
<p>To distinguish degrees of overlap, we then asked whether <b>at least half</b> of each person's rare
mapped gene hits were in genes seen in training. For each pair, <b>both</b> people, <b>one</b> or
<b>neither</b> met this threshold. This exploratory threshold had no effect on fitting or selection.</p>
<details><summary>Compare the initial and stricter overlap checks</summary><div class="inside">
<p class="note">The two people can have different genes. Overlap concerns gene identity,
even when the recorded variants differ.</p>
{table(columns, rows, "Any overlap and half overlap")}</div></details>"""


def outcome_table(counts):
    rows = []
    for code in STUDIES:
        m = counts["READ" if code=="COAD_READ" else code]
        a,b = m["positive_known"],m["positive_matched"]
        c,d = m["negative_known"],m["negative_matched"]
        rows.append([TITLES[code], f"{a-b} of {a}", percent(1-b/a), f"{c-d} of {c}",
                     percent(1-d/c), f"{100*(d/c-b/a):+.1f} pp"])
    return f"""<details><summary>Were mutation records missing more often in one outcome group?</summary>
<div class="inside"><p class="note">Compare unmatched records among people with a classifiable
outcome. The last column subtracts the negative group's missing percentage from the positive
group's, in percentage points. These descriptive counts cannot show what the missing records
would have scored.</p>
{table(["Study","Positive unmatched","Share","Negative unmatched","Share","Difference"],rows,"Matching by outcome")}
</div></details>"""


def html(data, counts=None):
    if counts is None:
        from .results import intake_counts
        counts = intake_counts()
    controls, selection_css = switcher()
    effects = "".join(influence(data,k) for k in ORDER)
    matrix = "".join(associations(data,k) for k in ORDER)
    groups = "".join(overlap(data,k) for k in ORDER)
    endpoints = "".join(f"<li>{ENDPOINTS[c]}</li>" for c in STUDIES)
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>Gene Dock V3.6 | Site differences</title>
<style>{CSS}{STYLE}{selection_css}</style></head><body>
<header><div class="wrap"><div class="brand"><span>Gene Dock &nbsp; / &nbsp; V3.6</span>
<span>Retrospective research</span></div>
<h1>Why do rankings change between sites?</h1>
<p>A large site can dominate a comparison or dilute a difference seen elsewhere. We checked
the same 13 models and eight studies as V3.5 for differences in recorded outcomes, case mix and
gene representation. This audit cannot identify a cause. The four-model default stays unchanged.</p>
</div></header>
<nav aria-label="Report sections"><div class="wrap">
<a href="#compare">Site influence</a><a href="#gaps">Site differences</a><a href="#genes">Rare genes</a>
<a href="#input">Study profiles</a><a href="#methods">Methods</a></div></nav>
<main class="wrap">
<section><div class="kicker">Key findings &nbsp; / &nbsp; Two ways a site matters</div>
<h2>Which sites shaped the result?</h2>
<p>Adaptive chooses from 13 models. Reference chooses among four without network propagation.
The fixed baseline uses common gene changes and counts. For every pair of people with opposite
outcomes, ranking the positive case higher earns one point. Ties earn half.</p>
{highlights(data)}</section>
<fieldset id="compare"><legend>Choose a comparison for sections 01–03</legend>{controls}
<section class="box" id="sites"><div class="kicker">01 &nbsp; / &nbsp; Site influence</div>
<h2>Does the result depend on how sites count?</h2>
<p>Positive changes in AUROC favour the first method. A gain of 0.01 is one extra ranking point
per 100 pairs. The dot weights every pair equally. The diamond gives each site equal weight.
The line shows the range after omitting one site's scores at a time.</p>
{effects}
<p class="note">The scale adjusts to each comparison. The line shows an omission range. No confidence levels are implied.
The two CPTAC-3 studies pool pairs. For TCGA pancreas all {data['PAAD']['pairs']:,} pairs required baseline fallback.
Fixed models can still be compared on those pairs.</p></section>
<section class="box" id="gaps"><div class="kicker">02 &nbsp; / &nbsp; Site differences</div>
<h2>Did larger gaps go with worse rankings?</h2>
<p>We measured how far each site's profile was from its training data, ignoring the direction
of that difference. Spearman rank correlation compares the size of this gap with the change
in AUROC at the same site. It ranges from −1 to +1.</p>
{matrix}
<a class="jump" href="#compare">Change comparison ↑</a></section>
<section class="box" id="genes"><div class="kicker">03 &nbsp; / &nbsp; Rare genes</div>
<h2>Were the rare genes represented in training?</h2>
{rare_intro(data)}
{groups}
<a class="jump" href="#compare">Change comparison ↑</a></section>
</fieldset>
<section id="input"><div class="kicker">04 &nbsp; / &nbsp; Study profiles</div>
<h2>Who was represented in the data?</h2>
<p>The same clinical fields can have different levels of completeness. A matched mutation
record does not tell us whether a gene was sequenced deeply enough. These tables describe
available records and mapped genes. They cannot measure laboratory coverage or assay quality.</p>
{intake(data)}
{outcome_table(counts)}
<details><summary>Which outcome did each study rank?</summary><div class="inside">
<p class="note">The first outcome is labelled positive in each comparison.</p><ul>{endpoints}</ul></div></details></section>
<section id="methods" class="box"><div class="kicker">05 &nbsp; / &nbsp; Methods and limits</div>
<h2>How to read these checks</h2>
<h3 class="section-title">Training and testing</h3>
<p>The five internal studies held out one TCGA tissue source site at a time. Transfer from colon
to rectum used the colon study for training and compared people within rectal sites. CPTAC-3 lung and
pancreas used their respective TCGA sources. All choices preceded the site audit.
The diagnostic fields did not change the model choices or filter out any sites.</p>
<h3 class="section-title">Sites and uncertainty</h3>
<p>Sites must contribute pairs with both outcomes to inform scoring.
We required five complete sites and variation in both measures for a rank correlation.
Each site has one vote. A large gap may reflect few people, differences in recording or
other factors. Omissions keep predictions fixed. They do not account for refitting.
Many comparisons were examined and some use the same training records.</p>
<h3 class="section-title">Gene representation</h3>
<p>Rare means observed in less than 1% of eligible training profiles. This includes genes
without a training hit. Each scored profile has a common and a rare hit. Each person
may contribute to multiple pairs, so the pairs are statistically dependent.</p>
<p><b>Research use only.</b> These comparisons do not establish clinical benefit or constitute
independent prostate validation. The studies have different outcomes and cannot be combined into one score.</p>
</section></main>
<footer><div class="wrap">Gene Dock V3.6 · Site differences · Offline report
<br>TCGA and CPTAC-3 via UCSC Xena GDC · STRING, Reactome and DepMap.
See NOTICE.md and docs/SHIFT.md in the source distribution for credits and reproduction instructions.</div></footer>
</body></html>
"""
