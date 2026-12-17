"""Check the release arithmetic and export approved numeric aggregates only."""

import json
import math

from .. import ARMS as ORIGINAL, check, load, sha
from ..series.results import OUT as PREVIOUS, csv_text, verify as verify_series
from . import ARMS, CODES, COMPARISONS, OUT, design

COVERAGE = ("rare", "novelty", "exact_any", "path_any", "physical_any", "dependency_any",
            "diagonal_changed", "exact_contact", "path_contact", "graph_contact", "top_share")
CONTROL = ("movable", "mean_moved", "observed", "median", "low", "high", "at_least")
SUMMARY_SHA = "f5a859123dfe85e6d5e653b4c3dc194044200d47ae39b914f1bcc1db81539189"


def _shape(row, keys):
    check(type(row) is dict and set(row) == set(keys), "Unexpected diagnostic fields")


def _number(x):
    return type(x) in (int, float) and math.isfinite(x)


def _range(x):
    check(type(x) is list and len(x) == 2 and all(_number(v) for v in x)
          and x[0] <= x[1], "Invalid diagnostic range")


def validate(data):
    design()
    _shape(data, CODES)
    previous = load(PREVIOUS / "summary.json")
    for code in CODES:
        old = previous[code]["result"]
        n, people = old["sample"]["pairs"], old["sample"]["paired_people"]
        row = data[code]
        _shape(row, ("models", "differences", "coverage", "shuffle", "refit"))
        models, dif = row["models"], row["differences"]
        _shape(models, ARMS)
        _shape(dif, COMPARISONS)
        for arm, result in models.items():
            _shape(result, ("points", "auc"))
            p = result["points"]
            check(_number(p) and 0 <= p <= n and p * 2 == int(p * 2)
                  and _number(result["auc"]) and result["auc"] == round(p / n, 7),
                  "Incorrect model totals")
            if arm in ORIGINAL:
                check(result == old["models"][arm], "Frozen benchmark drift")
        for key, (left, right) in COMPARISONS.items():
            item = dif[key]
            _shape(item, ("gained", "lost", "delta", "equal", "fixed", "omit"))
            gain, loss = item["gained"], item["lost"]
            check(all(_number(x) for x in (gain, loss, item["delta"], item["equal"]))
                  and min(gain, loss) >= 0 and gain + loss <= n
                  and gain - loss == models[left]["points"] - models[right]["points"]
                  and item["delta"] == round((gain - loss) / n, 7) and abs(item["equal"]) <= 1,
                  "Invalid paired change")
            for name in ("fixed", "omit"):
                _range(item[name])
        for new, original in (("graph_gain", "graph_added"), ("total", "graph_vs_direct"),
                              ("direct_gain", "direct_added"), ("direct_links", "direct_vs_diag")):
            a, b = dif[new], old["comparisons"][original]
            check([a["equal"], a["fixed"], a["omit"]] ==
                  [b["equal"], b["fixed_95"], b["omitted"]], "Frozen site check changed")
        r = row["refit"]
        if code == "COAD_READ":
            check(r is None, "Unexpected training refits on transfer")
        else:
            _shape(r, ("supported", "total", "interval", "limits", "positive"))
            check(r["total"] == previous[code]["flow"]["sites"] and
                  r["supported"] == old["valid_deletions"], "Refit support changed")
            if r["supported"] == r["total"]:
                _range(r["interval"])
                _range(r["limits"])
                check(type(r["positive"]) is int and 0 <= r["positive"] <= r["total"],
                      "Invalid refit count")
            else:
                check(all(r[k] is None for k in ("interval", "limits", "positive")),
                      "Incomplete refits require suppression")
        c, s = row["coverage"], row["shuffle"]
        _shape(c, COVERAGE)
        _shape(s, CONTROL)
        check(all(_number(x) for x in c.values()) and c["rare"] >= 1 and
              all(0 <= c[k] <= 1 for k in COVERAGE[1:]), "Invalid coverage")
        check(all(_number(x) for x in s.values())
              and 0 <= s["mean_moved"] <= s["movable"] <= people
              and s["low"] <= s["median"] <= s["high"] and 0 <= s["at_least"] <= 999
              and s["observed"] == dif["held_out_term"]["delta"], "Invalid shuffle")
    return previous


def render(data):
    from .report import html
    previous = validate(data)
    models = [("analysis", "arm", "points", "pairs", "auroc")]
    diffs = [("analysis", "comparison", "first", "second", "delta", "points_gained", "points_lost",
              "equal_site_delta", "fixed_low", "fixed_high", "omit_min", "omit_max")]
    refits = [("analysis", "graph_minus_path", "supported", "total", "approx_low",
               "approx_high", "min_delta", "max_delta", "positive_deletions")]
    coverage = [("analysis", "paired_people", *COVERAGE)]
    control = [("analysis", "draws", *CONTROL)]
    for code in CODES:
        row = data[code]
        s = previous[code]["result"]["sample"]
        for arm in ARMS:
            model = row["models"][arm]
            models.append((code, arm, model["points"], s["pairs"], model["auc"]))
        for key, (a, b) in COMPARISONS.items():
            d = row["differences"][key]
            diffs.append((code, key, a, b, d["delta"], d["gained"], d["lost"], d["equal"],
                          *d["fixed"], *d["omit"]))
        r = row["refit"] or {}
        refits.append((code, row["differences"]["propagation"]["delta"],
                       r.get("supported"), r.get("total"), *(r.get("interval") or [None] * 2),
                       *(r.get("limits") or [None] * 2), r.get("positive")))
        coverage.append((code, s["paired_people"], *(row["coverage"][k] for k in COVERAGE)))
        control.append((code, 999, *(row["shuffle"][k] for k in CONTROL)))
    return {"models.csv": csv_text(models), "differences.csv": csv_text(diffs),
            "refits.csv": csv_text(refits), "coverage.csv": csv_text(coverage),
            "shuffle.csv": csv_text(control), "index.html": html(data, previous),
            "summary.json": json.dumps(data, indent=2, allow_nan=False) + "\n"}


def verify():
    verify_series()
    check(sha(OUT / "summary.json") == SUMMARY_SHA, "Diagnostic summary changed")
    files = render(load(OUT / "summary.json"))
    check({p.name for p in OUT.iterdir()} == set(files), "Unexpected diagnostic output")
    for name, value in files.items():
        check((OUT / name).read_bytes() == value.encode("utf-8"), "Diagnostic report mismatch")
    return len(files)
