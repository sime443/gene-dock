"""Private cohort and site accounting for local studies. Never use in share/."""
from hashlib import sha256
from html import escape

import numpy as np

from .. import check
from ..series.report import table
from ..series.results import csv_text


STAGES = (("eligible", "Entered"), ("mapped", "Mapped hits"),
          ("mixed", "Common and rare hits"), ("paired_people", "Scored"))
LOSSES = (("no_hits", "No hits supplied"), ("unmapped_only", "All hits unmapped"),
          ("not_mixed", "Missing one hit type"), ("no_partner", "No opposite label at site"))


def site_flow(study, meta):
    """Partition the original roster by outcome and loss stage, including empty sites."""
    c = study.c
    mapped = study.keep
    mixed = np.zeros(len(c.y), dtype=bool)
    mixed[mapped] = study.mixed[10]
    sites, ix = np.unique(c.site, return_inverse=True)
    ix = ix.ravel()
    def count(mask):
        return np.bincount(ix[mask], minlength=len(sites))

    pos = c.y == 1
    n_pairs = count(mixed & pos) * count(mixed & ~pos)
    paired = mixed & (n_pairs[ix] > 0)
    masks = dict(eligible=np.ones(len(ix), dtype=bool), mapped=mapped, mixed=mixed,
                 paired_people=paired, no_hits=~mapped & (c.loss == 0),
                 unmapped_only=~mapped & (c.loss > 0), not_mixed=mapped & ~mixed,
                 no_partner=mixed & ~paired)
    check(np.all(sum(masks[k].astype(int) for k, _ in LOSSES) + paired == 1),
          "Inconsistent roster losses")
    # Distinct sealed rosters have separate key spaces. Never print roster identifiers.
    scope = meta["participants_sha256"] if meta else "fictional"
    result = []
    for site, pairs in zip(sites, n_pairs, strict=True):
        digest = sha256(f"site-v1/{scope}/{int(site)}".encode("ascii")).hexdigest()
        result.append(dict(site_key="K" + digest[:12], pairs=int(pairs)))
    check(len({r["site_key"] for r in result}) == len(result), "Site key collision")
    for name, mask in masks.items():
        for row, p, n in zip(result, count(mask & pos), count(mask & ~pos), strict=True):
            row[name] = int(p + n)
            row[name + "_positive"], row[name + "_negative"] = int(p), int(n)
    return result


def flow_csv(flow):
    return csv_text([tuple(flow[0]), *(tuple(r.values()) for r in flow)])


def attach_keys(flow, trace, *, splits):
    """The fitting code iterates sorted mapped sites. Shift skips zero-pair sites."""
    keep = "mapped" if splits else "pairs"
    pair_col = "test_pairs" if splits else "pairs"
    for site, row in zip((r for r in flow if r[keep]), trace, strict=True):
        check(site["pairs"] == row[pair_col], "Site trace and roster differ")
        row["site_key"] = site["site_key"]


def outcome(meta):
    if meta:
        endpoint, positive, negative = (escape(meta[k]) for k in ("endpoint", "positive", "negative"))
    else:
        endpoint, positive, negative = "Synthetic group", "One", "Zero"
    return (f"<b>{endpoint}</b><br>Positive (1) · {positive}<br>Negative (0) · {negative}")


def flow_panel(flow, meta):
    """Show the population before scores, with row losses by both outcomes."""
    def total(key):
        return sum(row[key] for row in flow)
    def line(k, title):
        return [title, f'{total(k+"_positive"):,}', f'{total(k+"_negative"):,}',
                f'{total(k):,}', str(sum(bool(r[k]) for r in flow))]
    columns = ["Stage", "Positive", "Negative", "People", "Sites"]
    stages = table(columns, [line(*r) for r in STAGES], "Roster by outcome")
    losses = table(["Reason", *columns[1:]], [line(*r) for r in LOSSES], "Reasons by outcome")
    lost = total("eligible") - total("paired_people")
    positive = total("eligible_positive") - total("paired_people_positive")
    if lost:
        lost_text = f"{lost:,} did not contribute ({positive:,} positive and {lost-positive:,} negative)."
        loss_table = losses + "<small>Each excluded person appears once. A site can have multiple reasons.</small>"
    else:
        lost_text = "Every roster member contributed."
        loss_table = ""
    site_rows = [[r["site_key"], r["eligible"], r["mapped"], r["mixed"], r["paired_people"],
                  r["pairs"], *[r[k] for k, _ in LOSSES]] for r in flow]
    sites = table(["Site key", "Entered", "Mapped", "Mixed", "Scored", "Pairs",
                   "No hits", "Unmapped only", "One hit type", "No partner"],
                  site_rows, "Flow for every site")
    counts = (meta or {}).get("import_counts")
    if counts is None:
        provenance = ("The study starts at the supplied roster. No source import counts are available. "
                      "An empty profile alone cannot distinguish missing data from an observed zero.")
    else:
        provenance = (f"Import counts across the roster · {counts['no_row']:,} with no row, "
                      f"{counts['filtered_only']:,} with only filtered rows, "
                      f"{counts['missing_symbol']:,} with missing symbols and no retained hit, "
                      f"{counts['retained']:,} with at least one retained hit. "
                      "These counts precede gene mapping. Assay coverage remains unknown.")
    return f"""<article><h2>Who reached scoring?</h2>
<p><b>{total('paired_people'):,} of {total('eligible'):,} people</b> contributed
{total('pairs'):,} within-site pairs. {lost_text}</p>{stages}
<p>Mapped profiles have at least one hit in the reference. Scoring requires both common
and rare hits under the training rules and someone with the opposite label at the same site.</p>
{loss_table}
<p>{provenance}</p><details><summary>All {len(flow)} sites, including exclusions</summary>
{sites}<small>Match site keys only within the same sealed roster. Small groups can be recognisable.
Keep these details private.</small></details></article>"""


def support_notice(r):
    """Keep the support status visible at the very top of a private report."""
    if r["status"] == "fallback_only":
        return "<br><b>Selection unavailable. Read the fixed models only.</b>"
    if r["status"] == "partial_fallback":
        return "<br><b>Partial fallback. Overall scores mix selection and baseline predictions.</b>"
    return ""


def support_panel(r, trace, pair_key):
    """Count actual differences in choice separately from scoring sites."""
    scored = [row for row in trace if row[pair_key]]
    active = [row for row in scored if row["supported"]]
    different = [row for row in active if row["adaptive"] != row["reference"]]
    top_n = sum(row[pair_key] == r["largest_pairs"] for row in scored)
    check(len(scored) == r["sites"] and sum(row[pair_key] for row in active) == r["supported_pairs"],
          "Site support counts disagree")
    share = r["largest_pairs"] / r["pairs"]
    if top_n > 1:
        top = (f"<b>{top_n} sites tied for the most pairs</b> at {r['largest_pairs']:,} "
               f"each ({share:.1%}). No single largest site is reported.")
    else:
        top = f"The largest site contributed {r['largest_pairs']:,} pairs ({share:.1%})."
    if not active:
        state = ("<p>No supported pairs. Fallback to baseline applied to all pairs. "
                 "Check training support before planning another study.</p>")
    else:
        vs_base = [row for row in active if row["adaptive"] != "anchor"]
        state = (f"<p>Adaptive and Reference chose different models at "
                 f"<b>{len(different)} of {len(active)} supported scoring sites</b>, "
                 f"covering {sum(row[pair_key] for row in different):,} pairs. "
                 f"Adaptive chose a model other than baseline at {len(vs_base)} of those "
                 f"{len(active)} supported sites. A different choice can leave the ranking unchanged.</p>")
        if len(active) < len(scored):
            state += ("<p>Site-specific selector effects are unavailable where fallback applied.</p>")
    return f"""<article><h2>Was selection supported?</h2>
<p>{r["supported_pairs"]:,} of {r["pairs"]:,} pairs supported selection across
{len(active)} of {len(scored)} scoring sites. {top}</p>{state}</article>"""


def interval_note(sites):
    method = ("all ordered site resamples" if sites <= 6 else
              "10,000 site resamples in a consistent order independent of site names")
    return (f"95% intervals for differences use {method}. The omission range drops one "
            "site’s scores at a time. Both keep predictions fixed and omit uncertainty "
            "from refitting. One correct ordering earns a point and a tie earns half. "
            "A person can contribute to many pairs.")
