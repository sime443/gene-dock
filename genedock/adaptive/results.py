"""Check aggregate consistency and render the pinned objects. Standard library only."""

import json
import math
from statistics import median

from .. import check, load, sha
from ..diagnostics.results import verify as verify_previous, OUT as PREVIOUS
from ..series.results import OUT as SERIES, csv_text
from . import ARMS, CODES, COMPARISONS, DRAWS, OUT, POLICIES, REFERENCE, design

SUMMARY_SHA = "af41b37d6459fde05b9b83344e872d198a4984e4cdf17150f9b7d0ba7eb49a55"
SENSITIVITY_SHA = "feceb363947e71ed9f16b7a1568d681b4b8022f8ef7646a37260ebddb0add2fc"
TARGETS = ("LUAD", "PAAD")
SUPPORT = ("splits", "supported_splits", "informative", "supported_informative",
           "pairs", "supported_pairs")
MODELS = ARMS + POLICIES
CONTROL = ("points", "pairs", "equal")
EXTERNAL = ("eligible", "mapped", "evaluated", "positive", "negative", "pairs")


def keys(obj, expected):
    check(type(obj) is dict and obj.keys() == set(expected), "Unexpected aggregate fields")


def number(v, low, high):
    check(type(v) in (int, float) and math.isfinite(v) and low <= v <= high, "Out of range")


def count(value):
    check(type(value) is int and value >= 0, "Invalid count")


def points(v, n):
    number(v, 0, n)
    check(2*v == int(2*v), "Invalid half-points")


def interval(v):
    check(type(v) is list and len(v) == 2, "Invalid interval")
    number(v[0], -1, 1)
    number(v[1], v[0], 1)


def validate_scores(row, n, external, comparisons=COMPARISONS):
    models, diffs = row["models"], row["differences"]
    keys(models, MODELS)
    keys(diffs, comparisons)
    for score in models.values():
        keys(score, ("points", "auc"))
        points(score["points"], n)
        number(score["auc"], 0, 1)
        check(abs(score["points"]/n - score["auc"]) < 6e-8, "Incorrect AUROC")
    for key, (a, b) in comparisons.items():
        entry = diffs[key]
        fields = ("delta", "fixed", "gained", "lost")
        keys(entry, fields if external else (*fields, "equal", "omit"))
        if not external:
            interval(entry["omit"])
            number(entry["equal"], -1, 1)
        interval(entry["fixed"])
        points(entry["gained"], n)
        points(entry["lost"], n)
        number(entry["delta"], -1, 1)
        if entry["gained"] == entry["lost"] == 0:
            check(entry["fixed"] == [0, 0] and
                  (external or (entry["omit"] == [0, 0] and entry["equal"] == 0)),
                  "Unchanged rankings cannot have nonzero effects")
        net = entry["gained"] - entry["lost"]
        check(entry["gained"] <= min(models[a]["points"], n - models[b]["points"]) and
              entry["lost"] <= min(models[b]["points"], n - models[a]["points"]) and
              entry["gained"] + entry["lost"] <= n and
              net == models[a]["points"] - models[b]["points"] and
              abs(net/n - entry["delta"]) < 6e-8, "Invalid comparison")


def validate_support(support, transfer=False):
    """Reconcile decisions, informative sites and scored pairs in both support groups."""
    keys(support, SUPPORT)
    for v in support.values():
        count(v)
    check(support["pairs"] > 0, "No evaluation pairs")
    if transfer:
        check(support["splits"] == 1, "Expected one source decision")
    fields = ("splits", "informative", "pairs")
    used = tuple(support["supported_" + key] for key in fields)
    unused = tuple(support[key] - n for key, n in zip(fields, used, strict=True))
    for splits, sites, pairs in (used, unused):
        check(splits >= 0 and 0 <= sites <= pairs and bool(sites) == bool(pairs),
              "Inconsistent site and pair support")
        # A single source-only transfer decision covers all target sites.
        check((sites == 0 or splits > 0) and (transfer or sites <= splits),
              "Inconsistent split support")


def selection_status(support):
    """Classify scored pairs, rather than counting unscored decisions."""
    if not support["supported_pairs"]:
        return "fallback_only"
    return "supported" if support["supported_pairs"] == support["pairs"] else "partial_fallback"


def validate_choices(choices, support, models, transfer=False):
    """Check decisions against support and the scores possible under those decisions."""
    keys(choices, POLICIES)
    n = support["pairs"]
    for key, obj in choices.items():
        keys(obj, (*ARMS, "fallback"))
        for name, totals in obj.items():
            keys(totals, ("pairs", "splits"))
            count(totals["pairs"])
            count(totals["splits"])
            check(totals["pairs"] == 0 or totals["splits"] > 0, "Missing split")
            if key == "reference" and name not in (*REFERENCE, "fallback"):
                check(totals["splits"] == 0, "Network selected by reference rule")
        for k in ("pairs", "splits"):
            check(sum(t[k] for t in obj.values()) == support[k] and
                  obj["fallback"][k] == support[k] - support["supported_" + k],
                  "Choice counts disagree")
        if not transfer:
            # Each recipe used on scored pairs needs at least one informative
            # split. A split without pairs cannot be counted as informative.
            low = sum(obj[k]["pairs"] > 0 for k in ARMS)
            high = sum(min(obj[k]["splits"], obj[k]["pairs"]) for k in ARMS)
            check(low <= support["supported_informative"] <= high,
                  "Choice counts incompatible with informative sites")
        for arm in ARMS:
            covered = obj[arm]["pairs"]
            if arm == "anchor":
                covered += obj["fallback"]["pairs"]
            if covered == n:
                check(models[key] == models[arm], "Single recipe score mismatch")
            elif covered:
                # Only pairs decided by a different recipe can change rank.
                check(abs(models[key]["points"] - models[arm]["points"]) <= n - covered,
                      "Choice counts incompatible with score")
    # Both selectors rank the same common menu with the same tie rule. A
    # different adaptive choice must come from the additional network options.
    for arm in REFERENCE:
        for unit in ("splits", "pairs"):
            check(choices["adaptive"][arm][unit] <= choices["reference"][arm][unit],
                  "Shared menu decisions disagree")


def validate_row(row, old, base, transfer=False):
    keys(row, ("models", "differences", "choices", "support", "effective"))
    s = row["support"]
    validate_support(s, transfer)
    n = s["pairs"]
    check(n == base["pairs"] and s["informative"] == base["informative_sites"],
          "Study population changed")
    keys(row["effective"], ("graph", "squared"))
    number(row["effective"]["graph"], 0, 10000)
    number(row["effective"]["squared"], 0, row["effective"]["graph"])
    validate_scores(row, n, False)
    validate_choices(row["choices"], s, row["models"], transfer)
    primary = row["differences"]["primary"]
    check(primary["gained"] + primary["lost"] <= graph_pairs(row),
          "More ranking changes than network pairs")
    for name in set(old) & set(ARMS):
        check(row["models"][name]["points"] == old[name]["points"], "Previous score changed")


def validate(data, diag):
    design()
    keys(data, ("studies", "external", "controls", "observed"))
    keys(data["studies"], CODES)
    keys(data["external"], TARGETS)
    keys(diag, (*CODES, *("CPTAC_" + k for k in TARGETS)))
    old, series = load(PREVIOUS / "summary.json"), load(SERIES / "summary.json")
    for key, row in data["studies"].items():
        transfer = key == "COAD_READ"
        validate_row(row, old[key]["models"], series[key]["result"]["sample"], transfer)
        if not transfer:
            check(row["support"]["splits"] == series[key]["flow"]["sites"],
                  "Mapped site count changed")
    for key, r in data["external"].items():
        keys(r, (*EXTERNAL, *POLICIES, "models", "differences"))
        for name in EXTERNAL:
            count(r[name])
        check(r["eligible"] >= r["mapped"] >= r["evaluated"] == r["positive"] + r["negative"]
              and min(r["positive"], r["negative"]) >= 10
              and r["pairs"] == r["positive"] * r["negative"], "Invalid target counts")
        validate_scores(r, r["pairs"], True)
        for label, menu in zip(POLICIES, (REFERENCE, ARMS), strict=True):
            check(r[label] in menu and r["models"][label] == r["models"][r[label]],
                  "Target selection mismatch")
        if r["adaptive"] in REFERENCE:
            primary = r["differences"]["primary"]
            check(r["adaptive"] == r["reference"] and primary["gained"] == primary["lost"] == 0,
                  "Shared source decisions disagree")
    for code, _, n, _ in entries(data):
        row = diag[code]
        keys(row, ("changed_training_rows", "points", "pairs"))
        count(row["changed_training_rows"])
        count(row["pairs"])
        points(row["points"], n)
        check(row["pairs"] == n, "Sensitivity population changed")
    trials = data["controls"]
    check(type(trials) is list and len(trials) == DRAWS, "Missing controls")
    for i, trial in enumerate(trials, 1):
        keys(trial, ("draw", "physical", "dependency", "scores"))
        count(trial["draw"])
        check(i == trial["draw"], "Control order mismatch")
        for layer in ("physical", "dependency"):
            q = trial[layer]
            keys(q, ("active", "moved"))
            count(q["moved"])
            count(q["active"])
            check(0 < q["moved"] <= q["active"] == trials[0][layer]["active"],
                  "Invalid permutation")
    for i, scores in enumerate([data["observed"]] + [t["scores"] for t in trials]):
        keys(scores, CODES)
        for code, v in scores.items():
            keys(v, CONTROL)
            s = data["studies"][code]
            count(v["pairs"])
            check(v["pairs"] == s["support"]["pairs"], "Control sample changed")
            points(v["points"], v["pairs"])
            number(v["equal"], 0, 1)
            if i == 0:
                check(v["points"] == s["models"]["graph"]["points"], "Graph mismatch")
    return series


def entries(data):
    for code in CODES:
        row = data["studies"][code]
        state = selection_status(row["support"])
        yield code, row, row["support"]["pairs"], state
    for code in TARGETS:
        row = data["external"][code]
        yield "CPTAC_" + code, row, row["pairs"], "source_selection"


def network(data, code):
    obs = data["observed"][code]
    values = [v["scores"][code]["points"] for v in data["controls"]]
    n = obs["pairs"]
    return (obs["points"]/n, min(values)/n, median(values)/n, max(values)/n,
            sum(v >= obs["points"] for v in values))


def graph_pairs(row):
    return sum(row["choices"]["adaptive"][k]["pairs"] for k in ARMS if k not in REFERENCE)


def render(data, diag):
    from .report import html
    series = validate(data, diag)
    models = [("analysis", "selection_status", "model", "points", "pairs", "auroc")]
    differences = [("analysis", "selection_status", "comparison", "first", "second",
                    "delta", "gained", "lost", "fixed_low", "fixed_high",
                    "equal_site_delta", "omit_min", "omit_max")]
    choices = [("analysis", "policy", "recipe", "decisions", "pairs")]
    support = [("analysis", *SUPPORT, "graph_pairs", "median_neighbours", "median_squared")]
    external = [("analysis", *EXTERNAL, *POLICIES)]
    nets = [("analysis", "draw", "physical_active", "physical_moved", "dependency_active",
             "dependency_moved", "points", "pairs", "equal_site_auroc")]
    sharp = [("analysis", "changed_training_rows", "pairs", "graph_points", "squared_points",
              "restored_points", "restored_auroc", "restored_minus_graph")]
    for code, row, n, state in entries(data):
        for name in MODELS:
            m = row["models"][name]
            models.append((code, state, name, m["points"], n, m["auc"]))
        for name, (first, second) in COMPARISONS.items():
            d = row["differences"][name]
            differences.append((code, state, name, first, second, d["delta"], d["gained"],
                                d["lost"], *d["fixed"], d.get("equal"), *d.get("omit", (None, None))))
        q = diag[code]
        g = row["models"]["graph"]["points"]
        sharp.append((code, q["changed_training_rows"], n, g, row["models"]["squared"]["points"],
                      q["points"], round(q["points"]/n, 7), round((q["points"]-g)/n, 7)))
        if state == "source_selection":
            external.append((code, *(row[k] for k in (*EXTERNAL, *POLICIES))))
            continue
        for policy in POLICIES:
            for arm in (*ARMS, "fallback"):
                c = row["choices"][policy][arm]
                choices.append((code, policy, arm, c["splits"], c["pairs"]))
        support.append((code, *(row["support"][k] for k in SUPPORT), graph_pairs(row),
                        row["effective"]["graph"], row["effective"]["squared"]))
        for i in range(DRAWS + 1):
            t = data["controls"][i-1] if i else None
            v = t["scores"][code] if i else data["observed"][code]
            movement = [t[layer][key] if i else None for layer in ("physical", "dependency")
                        for key in ("active", "moved")]
            nets.append((code, i, *movement, *(v[k] for k in CONTROL)))
    return {"summary.json": dump(data), "sensitivity.json": dump(diag),
            "scores.csv": csv_text(models), "comparisons.csv": csv_text(differences),
            "choices.csv": csv_text(choices), "networks.csv": csv_text(nets),
            "coverage.csv": csv_text(support), "external.csv": csv_text(external),
            "sensitivity.csv": csv_text(sharp), "index.html": html(data, diag, series)}


def dump(obj):
    return json.dumps(obj, indent=2, allow_nan=False) + "\n"


def reference():
    check(sha(OUT / "summary.json") == SUMMARY_SHA and
          sha(OUT / "sensitivity.json") == SENSITIVITY_SHA, "Reference aggregates changed")
    return load(OUT / "summary.json"), load(OUT / "sensitivity.json")


def verify():
    verify_previous()
    files = render(*reference())
    check({p.name for p in OUT.iterdir()} == set(files), "Unexpected adaptive output")
    for name, value in files.items():
        check((OUT / name).read_bytes() == value.encode("utf-8"), "Adaptive output mismatch")
    return len(files)
