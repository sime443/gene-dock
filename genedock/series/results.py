"""Validate the frozen aggregate schema and export fixed columns. Standard library only."""

import csv
import io
import json
import math

from .. import ARMS, CONTRASTS, check, load, sha
from . import ANALYSES, PROJECTS, SERIES, TRANSFER, design
from .sources import sources

OUT = SERIES / "results"
FLOW = ("primary", "allowed", "known", "eligible", "positive", "mapped", "sites", "smallest_training")
SAMPLE = ("people", "paired_people", "informative_sites", "pairs", "effective_sites", "maximum_share")


def _number(v):
    return type(v) in (int, float) and math.isfinite(v)


def _expect(obj, keys):
    check(type(obj) is dict and set(obj) == set(keys), "Unexpected summary fields")


def validate(data):
    """This schema covers only the locked projects, including the ineligible READ analysis."""
    _expect(data, ANALYSES)
    for code in ANALYSES:
        row = data[code]
        _expect(row, ("flow", "status", "result"))
        f, r = row["flow"], row["result"]
        _expect(f, FLOW)
        check(all(type(v) is int and v >= 0 for v in f.values())
              and f["primary"] >= f["allowed"] >= f["known"] >= f["eligible"]
              >= f["mapped"] >= f["sites"] >= 3 and 0 < f["positive"] < f["eligible"],
              "Invalid selection counts")
        if code == "READ":
            check(r is None and row["status"] == "insufficient_training"
                  and f["smallest_training"] <= 100, "Expected unsupported rectal analysis")
            continue
        transfer = code == TRANSFER
        check(row["status"] == ("transfer" if transfer else "estimated")
              and f["smallest_training"] > 100, "Incorrect study mode")
        if transfer:
            check(f == dict(data["READ"]["flow"], smallest_training=data["COAD"]["flow"]["eligible"]),
                  "Transfer cohorts disagree")
        _expect(r, ("sample", "valid_deletions", "models", "comparisons"))
        s, m, d, count = r["sample"], r["models"], r["comparisons"], r["valid_deletions"]
        _expect(s, SAMPLE)
        check(all(type(s[k]) is int for k in SAMPLE[:4]) and
              f["mapped"] >= s["people"] >= s["paired_people"] >= 20
              and 3 <= s["informative_sites"] <= f["sites"]
              and s["pairs"] >= s["informative_sites"]
              and 1 <= s["effective_sites"] <= s["informative_sites"]
              and 0 < s["maximum_share"] < 1, "Invalid evaluation support")
        check((count is None) if transfer else (type(count) is int and 0 <= count <= f["sites"]),
              "Invalid refit count")
        _expect(m, ARMS)
        _expect(d, CONTRASTS)
        for arm in ARMS:
            _expect(m[arm], ("points", "auc"))
            p = m[arm]["points"]
            check(_number(p) and 0 <= p <= s["pairs"] and p * 2 == int(p * 2)
                  and _number(m[arm]["auc"]) and m[arm]["auc"] == round(p / s["pairs"], 7),
                  "Inconsistent point total")
        for name, (a, b) in CONTRASTS.items():
            v = d[name]
            _expect(v, ("delta", "equal", "fixed_95", "omitted", "refit_95"))
            check(_number(v["delta"]) and _number(v["equal"]) and abs(v["equal"]) <= 1
                  and v["delta"] == round((m[a]["points"] - m[b]["points"]) / s["pairs"], 7),
                  "Inconsistent contrast")
            for metric in ("fixed_95", "omitted", "refit_95"):
                ci = v[metric]
                if metric == "refit_95" and count != f["sites"]:
                    check(ci is None, "Incomplete refits must have no interval")
                else:
                    check(type(ci) is list and len(ci) == 2 and all(map(_number, ci))
                          and ci[0] <= ci[1], "Invalid interval")
    return data


def csv_text(rows):
    out = io.StringIO(newline="")
    csv.writer(out, lineterminator="\n").writerows(rows)
    return out.getvalue()


def render(data):
    from .report import html
    validate(data)
    flow = [("analysis", "status", *FLOW, *SAMPLE, "supported_deletions")]
    models = [("analysis", "model", "points", "pairs", "within_site_auroc")]
    comparisons = [("analysis", "first", "second", "delta", "equal_site_delta",
                    "fixed_lo", "fixed_hi", "omit_min", "omit_max", "refit_lo", "refit_hi")]
    for code in ANALYSES:
        obj = data[code]
        r = obj["result"]
        flow.append((code, obj["status"], *(obj["flow"][k] for k in FLOW),
                     *(r["sample"][k] if r else None for k in SAMPLE),
                     r["valid_deletions"] if r else None))
        if not r:
            continue
        for arm in ARMS:
            model = r["models"][arm]
            models.append((code, arm, model["points"], r["sample"]["pairs"], model["auc"]))
        for name, (a, b) in CONTRASTS.items():
            d = r["comparisons"][name]
            comparisons.append((code, a, b, d["delta"], d["equal"], *d["fixed_95"],
                                *d["omitted"], *(d["refit_95"] or [None, None])))
    return {"summary.json": json.dumps(data, indent=2, allow_nan=False) + "\n",
            "flow.csv": csv_text(flow), "models.csv": csv_text(models),
            "comparisons.csv": csv_text(comparisons), "index.html": html(data)}


def verify():
    check(tuple(design()["questions"]) == PROJECTS and len(sources()) == 24, "Design mismatch")
    check(sha(OUT / "summary.json") ==
          "35535816a4006d321778ea5abffb4c05ced1a3395cb74466b1da96ea347c4be7",
          "Unexpected frozen series aggregates")
    files = render(load(OUT / "summary.json"))
    check({p.name for p in OUT.iterdir()} == set(files), "Unexpected series outputs")
    for name, value in files.items():
        check((OUT / name).read_bytes() == value.encode("utf-8"), "Series outputs disagree")
    return len(files)
