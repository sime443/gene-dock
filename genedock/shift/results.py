"""Reconcile every published aggregate to its checked V3.5 denominator and model."""

import json

from .. import check, load, sha
from ..adaptive.results import keys, count, number, points, selection_status
from ..robustness.results import frozen as baseline, verify as verify_previous
from ..series.results import csv_text
from . import ALL, BANDS, CLINICAL, COMPARISONS, METRICS, OUT, STUDIES

PIN = "94e4b366a67a400e041265413b6747a964c64f7a0c0ef2884e883253072c1196"
INTAKE_PIN = "5abbf2b70c82d5b68763d273b3477dc1525fb45a227b677798ed4ddc406d9bf9"
BASE = ("pairs", "people", "sites", "largest_pairs", "supported_pairs", "status")
PROFILE = ("allowed", "known", "eligible", *METRICS)
DIFF = ("delta", "equal", "largest", "rest", "low", "high", "composition", "within")
RANK = ("n", "rho", "low", "high", "omissions")


def _close(x, expected, tolerance=6e-8):
    number(x, -1, 1)
    check(abs(x - expected) <= tolerance, "Aggregate arithmetic mismatch")


def _profile(p, local):
    keys(p, PROFILE)
    count(p["eligible"])
    check(p["eligible"] > 0, "Empty profile")
    if local:
        check(all(p[k] is None for k in ("allowed", "known", *CLINICAL)),
              "Local studies have no intake data")
    else:
        count(p["allowed"])
        count(p["known"])
        check(p["allowed"] >= p["known"] >= p["eligible"], "Invalid intake order")
        _close(p["missing_outcome"], 1 - p["known"]/p["allowed"])
        _close(p["missing_calls"], 1 - p["eligible"]/p["known"])
        number(p["age_missing"], 0, 1)
        check((p["age"] is None) == (p["age_missing"] == 1), "Invalid age coverage")
    for key in METRICS:
        if key in CLINICAL and p[key] is None:
            continue
        number(p[key], 0, float("inf") if key in ("median_hits","age") else 1)


def _association(a, sites):
    keys(a, RANK)
    count(a["n"])
    count(a["omissions"])
    check(a["omissions"] <= a["n"] <= sites, "Unexpected site count")
    if a["rho"] is not None:
        number(a["rho"],-1,1)
        check(a["n"] >= 5, "Too few complete sites")
    else:
        check(not a["omissions"], "Omissions without association")
    if a["omissions"]:
        number(a["low"],-1,1)
        number(a["high"],a["low"],1)
    else:
        check(a["low"] is None and a["high"] is None, "Missing omission denominator")


def validate_row(row, *, old=None, pooled=False, transfer=False):
    local = old is None
    keys(row, (*BASE, "profiles", "strata", "contrasts", "associations", "any_shared_pairs"))
    n = row["pairs"]
    for key in ("pairs","people","supported_pairs","any_shared_pairs"):
        count(row[key])
    check(n > 0 and 20 <= row["people"] <= 2*n and row["supported_pairs"] <= n
          and row["any_shared_pairs"] <= n, "Invalid denominators")
    if pooled:
        check(row["sites"] is None and row["largest_pairs"] is None and transfer
              and row["supported_pairs"] == n, "Pooled sites cannot be inferred")
    else:
        count(row["sites"])
        count(row["largest_pairs"])
        check(3 <= row["sites"] <= n and row["sites"]*row["largest_pairs"] >= n and
              row["largest_pairs"] <= n-row["sites"]+1, "Invalid site weights")
    check(row["status"] == ("source_selection" if pooled else selection_status(row)),
          "Invalid support status")
    if not local:
        check(all(old[k] == row[k] for k in BASE), "Previous study coverage changed")
    keys(row["profiles"], ("source","target"))
    p = row["profiles"]["target"]
    _profile(p,local)
    check(p["eligible"] >= row["people"] and p["mixed"]+6e-8 >= row["people"]/p["eligible"],
          "Unexpected scored population")
    if transfer:
        _profile(row["profiles"]["source"],False)
    else:
        check(row["profiles"]["source"] is None, "Unexpected independent source")
    keys(row["strata"], BANDS)
    for part in row["strata"].values():
        keys(part, ("pairs","points"))
        count(part["pairs"])
        keys(part["points"], ALL)
        for value in part["points"].values():
            points(value,part["pairs"])
    check(sum(p["pairs"] for p in row["strata"].values()) == n and
          row["strata"]["both"]["pairs"] <= row["any_shared_pairs"], "Overlap bands disagree")
    totals = {m:sum(p["points"][m] for p in row["strata"].values()) for m in ALL}
    if not local:
        check(all(old["models"][k]["points"] == v for k,v in totals.items()),
              "V3.5 score changed")
    keys(row["contrasts"], COMPARISONS)
    keys(row["associations"], () if pooled else COMPARISONS)
    for name,(a,b) in COMPARISONS.items():
        d = row["contrasts"][name]
        keys(d, DIFF)
        _close(d["delta"],(totals[a]-totals[b])/n)
        if pooled:
            check(all(d[k] is None for k in DIFF[1:]), "Unexpected pooled site measurement")
            continue
        for k in DIFF[1:6]:
            number(d[k],-1,1)
        check(d["low"] <= d["rest"] <= d["high"], "Invalid omission range")
        share = row["largest_pairs"]/n
        _close(d["delta"], d["largest"]*share + d["rest"]*(1-share),1.1e-7)
        if d["composition"] is None:
            check(d["within"] is None, "Incomplete decomposition")
        else:
            for key in ("composition", "within"):
                number(d[key],-2,2)
            check(abs(d["composition"] + d["within"] - d["largest"] + d["rest"]) < 2.1e-7,
                  "Site difference does not reconcile")
        if not local:
            top = old["models"][a]["largest"] - old["models"][b]["largest"]
            _close(d["largest"], top / row["largest_pairs"])
            if name in old["differences"]:
                original = old["differences"][name]
                check(d["equal"] == original["equal"] and [d["low"],d["high"]] == original["omit"],
                      "Site summary changed")
        keys(row["associations"][name], METRICS)
        for metric, entry in row["associations"][name].items():
            _association(entry, row["sites"])
            if local and metric in CLINICAL:
                check(entry["n"] == 0, "Missing intake information treated as measured")


def validate(data):
    check(tuple(data) == STUDIES, "Expected all eight analyses in order")
    old = baseline()
    for code, row in data.items():
        pooled = code.startswith("CPTAC_")
        validate_row(row, old=old[code], pooled=pooled, transfer=pooled or code=="COAD_READ")


def mix_limit(r):
    """Conservative absolute bound from total variation, rounded upward."""
    if r["largest_pairs"] is None:
        return None
    outside = r["pairs"] - r["strata"]["both"]["pairs"]
    small = min(r["largest_pairs"],r["pairs"]-r["largest_pairs"])
    return min(2, (2*outside*10**7 + small-1)//small/10**7)


def intake_counts():
    check(sha(OUT/"intake.json") == INTAKE_PIN, "Unexpected record matching snapshot")
    return load(OUT/"intake.json")


def matches(data, counts):
    fields = ("positive_known","positive_matched","negative_known","negative_matched")
    keys(counts, tuple("READ" if k=="COAD_READ" else k for k in STUDIES))
    rows = [("study",*fields,"missing_positive","missing_negative","missing_rate_gap")]
    for code in STUDIES:
        m = counts["READ" if code=="COAD_READ" else code]
        keys(m, fields)
        for v in m.values():
            count(v)
        p = data[code]["profiles"]["target"]
        a,b,c,d = (m[k] for k in fields)
        check(0 < b <= a and 0 < d <= c and a+c == p["known"] and b+d == p["eligible"],
              "Outcome totals disagree with sample flow")
        _close(p["positive"],b/(b+d))
        rows.append((code,a,b,c,d,round(1-b/a,7),round(1-d/c,7),round(d/c-b/a,7)))
    return csv_text(rows)


def tables(data):
    profiles = [("study","role",*PROFILE)]
    support = [("study",*BASE,"both_any_overlap")]
    strata = [("study","status","band","pairs","method","points","auroc")]
    differences = [("study","status","first","second",*DIFF,"abs_composition_bound")]
    association = [("study","status","first","second","gap",*RANK)]
    for code, r in data.items():
        status = r["status"]
        support.append((code,*(r[k] for k in BASE),r["any_shared_pairs"]))
        for role in ("source","target"):
            p = r["profiles"][role]
            if p:
                profiles.append((code,role,*(p[k] for k in PROFILE)))
        for band in BANDS:
            part = r["strata"][band]
            n = part["pairs"]
            for model in ALL:
                v = part["points"][model]
                strata.append((code,status,band,n,model,v,round(v/n,7) if n else None))
        for name,(a,b) in COMPARISONS.items():
            differences.append((code,status,a,b,*(r["contrasts"][name][k] for k in DIFF),mix_limit(r)))
            if r["associations"]:
                for metric in METRICS:
                    item = r["associations"][name][metric]
                    association.append((code,status,a,b,metric,*(item[k] for k in RANK)))
    return {name+".csv":csv_text(rows) for name,rows in (
        ("profiles",profiles),("coverage",support),("overlap",strata),
        ("contrasts",differences),("associations",association))}


def render(data):
    from .report import html
    validate(data)
    counts = intake_counts()
    return {"intake.json":json.dumps(counts,indent=2,allow_nan=False)+"\n",
            "matching.csv":matches(data, counts),"summary.json":json.dumps(data,indent=2,allow_nan=False)+"\n",
            **tables(data),"index.html":html(data,counts)}


def frozen():
    check(sha(OUT/"summary.json")==PIN,"Unexpected site comparison snapshot")
    return load(OUT/"summary.json")


def verify():
    verify_previous()
    files = render(frozen())
    check({p.name for p in OUT.iterdir()}==set(files), "Unexpected site comparison files")
    for name, content in files.items():
        check((OUT/name).read_bytes()==content.encode("utf-8"),"Site comparison output mismatch")
    return len(files)
