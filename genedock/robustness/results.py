"""Check the aggregate reference and rebuild every V3.5 table without numerical packages."""
import json

from .. import check, load, sha
from ..adaptive import REFERENCE
from ..adaptive.results import (count, entries, interval, keys, number, points, reference,
                                selection_status, verify as previous)
from ..series.results import csv_text
from . import ALL, ARMS, CONTRASTS, OUT, POLICIES, STUDIES

PIN = "88649d79abbff210298b1c5acc13c9a8ec2c9f49c97ce71db2b32166b0638cab"
SWITCH = ("decisions_changed", "pairs_changed", "network_pairs", "baseline_pairs")
DIAG = ("tested_decisions", "tested_pairs", "better", "even", "worse", "inner_delta", "outer_delta")
FIELDS = ("status", "pairs", "people", "sites", "largest_pairs", "supported_pairs", "decisions",
          "models", "choices", "differences", "source", "diagnostics")


def close(x, y):
    number(x, -1, 1)
    check(abs(x - y) < 6e-8, "Ranking arithmetic changed")


def validate_row(row, *, pooled=False, transfer=False):
    keys(row, FIELDS)
    n = row["pairs"]
    for k in ("pairs", "people", "supported_pairs", "decisions"):
        count(row[k])
    check(n > 0 and row["decisions"] > 0 and 20 <= row["people"] <= 2*n
          and row["supported_pairs"] <= n, "Inconsistent study size")
    top = row["largest_pairs"]
    if pooled:
        check(row["sites"] is None and top is None, "No site codes on pooled rows")
    else:
        count(row["sites"])
        count(top)
        check(3 <= row["sites"] <= n and top * row["sites"] >= n
              and top <= n - row["sites"] + 1, "Invalid site coverage")
    if transfer:
        check(row["decisions"] == 1 and row["supported_pairs"] == n, "Missing source coverage")
        keys(row["source"], POLICIES)
        src = row["source"]
        check(src["reference"] in REFERENCE and src["adaptive"] in ARMS and
              src["guarded"] in (src["adaptive"], "anchor") and
              src["restricted"] in (src["adaptive"], src["reference"]), "Bad source choices")
    else:
        check(not pooled and row["source"] is None and row["decisions"] >= row["sites"],
              "Expected a separate decision per site")
    check(row["status"] == ("source_selection" if pooled else selection_status(row)), "Status mismatch")
    models = row["models"]
    keys(models, ALL)
    for name, m in models.items():
        keys(m, ("points", "auc", "largest"))
        points(m["points"], n)
        close(m["auc"], m["points"]/n)
        if pooled:
            check(m["largest"] is None, "Pooled rows cannot identify a site")
        else:
            points(m["largest"], top)
            points(m["points"] - m["largest"], n-top)
        if name in POLICIES:
            if transfer:
                check(m == models[src[name]], "Source model did not supply the score")
            elif not row["supported_pairs"]:
                check(m == models["anchor"], "Unsupported policy drift")
    keys(row["choices"], POLICIES)
    for name, c in row["choices"].items():
        keys(c, SWITCH)
        for v in c.values():
            count(v)
        check(c["decisions_changed"] <= row["decisions"] and c["pairs_changed"] <= row["supported_pairs"]
              and c["network_pairs"] + c["baseline_pairs"] <= n
              and c["baseline_pairs"] >= n-row["supported_pairs"], "Invalid choice counts")
        if not c["pairs_changed"]:
            check(models[name] == models["adaptive"], "Identical choices must score identically")
        if transfer:
            changed = int(src[name] != src["adaptive"])
            check(c == dict(decisions_changed=changed, pairs_changed=n*changed,
                            baseline_pairs=n*int(src[name]=="anchor"),
                            network_pairs=n*int(src[name] not in REFERENCE)), "Incorrect transfer counts")
    a, r, g, t = (row["choices"][k] for k in ("adaptive", "reference", "guarded", "restricted"))
    check(a["pairs_changed"] == a["decisions_changed"] == r["network_pairs"] == 0
          and g["baseline_pairs"] == a["baseline_pairs"] + g["pairs_changed"]
          and r["pairs_changed"] == a["network_pairs"] == t["network_pairs"] + t["pairs_changed"],
          "Fallback logic mismatch")
    keys(row["differences"], CONTRASTS)
    for k, (u,v) in CONTRASTS.items():
        d = row["differences"][k]
        keys(d, ("gained", "lost", "delta", "equal", "fixed", "omit"))
        net = models[u]["points"] - models[v]["points"]
        close(d["delta"], net/n)
        points(d["gained"], n)
        points(d["lost"], n)
        changed = d["gained"] + d["lost"]
        check(d["gained"] - d["lost"] == net and changed <= n, "Gain/loss mismatch")
        if v == "adaptive":
            check(changed <= row["choices"][u]["pairs_changed"], "Too many changed points")
        if k == "adaptive_reference":
            check(changed <= a["network_pairs"], "Unexpected network gains")
        interval(d["fixed"])
        if pooled:
            check(d["equal"] is None and d["omit"] is None, "Pooled site contrast")
        else:
            number(d["equal"], -1, 1)
            interval(d["omit"])
            rest = (net - models[u]["largest"] + models[v]["largest"]) / (n-top)
            check(d["omit"][0]-6e-8 <= rest <= d["omit"][1]+6e-8, "Site omission mismatch")
        if not changed:
            check(d["fixed"] == [0, 0] and (pooled or (d["equal"] == 0 and d["omit"] == [0, 0])),
                  "Identical rankings cannot have nonzero differences")
    keys(row["diagnostics"], ("anchor", "reference"))
    for name, diag in row["diagnostics"].items():
        keys(diag, DIAG)
        for k in DIAG[:5]:
            count(diag[k])
        m = diag["tested_pairs"]
        expected = n - a["baseline_pairs"] if name == "anchor" else a["network_pairs"]
        check(m == expected and bool(m) == bool(diag["tested_decisions"]) and
              diag["better"]+diag["worse"]+diag["even"] == diag["tested_decisions"]
              <= min(m, row["decisions"]), "Inconsistent test diagnostics")
        if m:
            number(diag["inner_delta"], -1, 1)
            close(diag["outer_delta"], (models["adaptive"]["points"]-models[name]["points"])/m)
        else:
            check(diag["inner_delta"] is None and diag["outer_delta"] is None, "No testable choices")


def validate(data):
    check(tuple(data) == STUDIES, "Expected all eight studies in order")
    for code, old, n, status in entries(reference()[0]):
        r = data[code]
        pooled = code.startswith("CPTAC_")
        validate_row(r, pooled=pooled, transfer=pooled or code == "COAD_READ")
        check((n, status) == (r["pairs"], r["status"]), "V3.4 pair coverage changed")
        for name, original in old["models"].items():
            check(all(r["models"][name][k] == v for k, v in original.items()), "V3.4 score changed")
        for key, old_name in (("adaptive_reference", "primary"), ("adaptive_anchor", "adaptive_base")):
            check(all(r["differences"][key][k] == v for k,v in old["differences"][old_name].items()),
                  "V3.4 paired statistics changed")


def tables(data):
    scores = [("study","status","model","pairs","points","auroc","largest_site_points")]
    coverage = [("study", *FIELDS[:7])]
    diff = [("study","status","first","second","delta","gained","lost","fixed_low","fixed_high",
             "equal_site","omit_min","omit_max")]
    choices = [("study","status","rule","source_model", *SWITCH)]
    diags = [("study","status","adaptive_against", *DIAG)]
    for code, r in data.items():
        st = r["status"]
        coverage.append((code, *(r[k] for k in FIELDS[:7])))
        for name in ALL:
            s = r["models"][name]
            scores.append((code,st,name,r["pairs"],s["points"],s["auc"],s["largest"]))
        for k, (u,v) in CONTRASTS.items():
            d = r["differences"][k]
            diff.append((code,st,u,v,d["delta"],d["gained"],d["lost"],*d["fixed"],
                         d["equal"],*(d["omit"] or (None,None))))
        for name in POLICIES:
            choices.append((code,st,name,(r["source"] or {}).get(name),
                            *(r["choices"][name][k] for k in SWITCH)))
        for name in ("anchor", "reference"):
            diags.append((code,st,name,*(r["diagnostics"][name][k] for k in DIAG)))
    return {k+".csv": csv_text(rows) for k,rows in (
        ("scores",scores),("comparisons",diff),("choices",choices),("coverage",coverage),
        ("diagnostics",diags))}


def render(data):
    from .report import html
    validate(data)
    return {"summary.json": json.dumps(data, indent=2, allow_nan=False)+"\n",
            **tables(data), "index.html": html(data)}


def frozen():
    check(sha(OUT/"summary.json") == PIN, "Unexpected V3.5 summary")
    return load(OUT/"summary.json")


def verify():
    previous()
    files = render(frozen())
    check({p.name for p in OUT.iterdir()} == set(files), "Unexpected robustness files")
    for name, content in files.items():
        check((OUT/name).read_bytes() == content.encode("utf-8"), "Robustness output mismatch")
    return len(files)
