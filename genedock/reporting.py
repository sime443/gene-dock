"""Select a fixed reporting population and check every field before export."""

from math import isfinite
from . import ARMS, CONTRASTS, check

SIZE = {"people": 891, "paired_people": 869, "pairs": 9109, "informative_sites": 22}
MODELS = ARMS + (
    "common", "counts", "half", "half_direct", "half_graph", "half_split", "unscaled",
    "rare_gene", "rare_path", "seen_direct", "seen_graph", "unseen",
)
COMPARISONS = {
    **CONTRASTS,
    'counts_added': ('anchor', 'common'),
    'diag_added': ('diagonal', 'anchor'),
    'half_total': ('half_direct', 'common'),
    'rescaling': ('half', 'common'),
    'half_rare': ('half_direct', 'half'),
    'unscaled_rare': ('unscaled', 'common'),
    'half_graph_added': ('half_graph', 'half'),
    'half_graph_vs_direct': ('half_graph', 'half_direct'),
    'genes_added': ('rare_gene', 'anchor'),
    'pathways_added': ('rare_path', 'anchor'),
    'seen_added': ('seen_direct', 'anchor'),
    'absent_alone': ('unseen', 'anchor'),
    'direct_unseen_difference': ('direct', 'seen_direct'),
    'graph_unseen_difference': ('graph', 'seen_graph'),
}
WEIGHTS = ("zero", "hundredth", "tenth", "one", "ten", "common_count", "rare_count",
           "unresolved_count", "both_counts")
VARIANTS = ("penalty_1", "penalty_100", "permille_5_same_rows", "permille_20_same_rows")
SHUFFLES = ("exact_rare_count", "tp53_and_rare_band")
CHALLENGERS = ("direct", "graph")


def require_size(table):
    check(all(table["sample"][k] == n for k, n in SIZE.items()), "Unexpected study population")


def project(run):
    """Construct aggregate output from in-memory estimates. Never copy input records."""
    base = run["benchmark"]["mixed"]
    require_size(base)
    result = {"sample": dict(SIZE), "models": {}, "comparisons": {}, "weights": {},
              "sensitivity": {}, "reassignment": {}, "refit": {}, "screen": {}}

    def number(v):
        return round(float(v), 8)

    def interval(v):
        check(len(v) == 2, "Expected a pair of limits")
        return [number(x) for x in v]

    for k in MODELS:
        row = base["models"][k]
        result["models"][k] = {
            "points": float(row["points"]), "auc": number(row["auc"]),
            "equal_site": round(float(row["equal_site"]), 3), "ap": round(float(row["ap"]), 3),
        }
    for name, (u, v) in COMPARISONS.items():
        row = base["contrasts"][name]
        check((row["first"], row["second"]) == (u, v), "Unexpected comparison")
        result["comparisons"][name] = {
            "delta": number(row["delta"]), "fixed_95": interval(row["fixed_95"]),
        }
    refits = run["deletions"]["views"]["reclassified"]["metrics"]
    review = run["count_review"]
    for k in (*CONTRASTS, "unscaled_rare"):
        row = (review["refit_zero"]["direct_added"] if k == "unscaled_rare" else refits[k])["auc"]
        check(row["refits"] == 35 and number(row["estimate"]) == result["comparisons"][k]["delta"],
              "Inconsistent refit")
        result["refit"][k] = interval(row["approx95"])
    for k in WEIGHTS:
        row = review["weight_grid"][k]
        require_size(row)
        result["weights"][k] = {
            "anchor": number(row["models"]["anchor"]["auc"]),
            "direct": number(row["models"]["direct"]["auc"]),
            "delta": number(row["contrasts"]["direct_added"]["delta"]),
            "fixed_95": interval(row["contrasts"]["direct_added"]["fixed_95"]),
        }
    for k in VARIANTS:
        row = run["sensitivity"][k]
        require_size(row)
        result["sensitivity"][k] = {name: number(row["contrasts"][name]["delta"])
                                    for name in CONTRASTS}
    for k in SHUFFLES:
        row = run["controls"][k]
        check(row["pairs"] == SIZE["pairs"], "Invalid shuffle population")
        result["reassignment"][k] = {}
        for arm in CHALLENGERS:
            m = row["arms"][arm]
            check(m["draws"] == 999 and number(m["delta"]) ==
                  result["comparisons"][arm + "_added"]["delta"], "Invalid shuffle")
            result["reassignment"][k][arm] = number(m["add_one"])
    for arm in CHALLENGERS:
        row = base["contrasts"][arm + "_added"]
        result["screen"][arm] = {
            "equal_site_nondecreasing": bool(row["equal_delta"] >= 0),
            "ap_nondecreasing": bool(row["ap_delta"] >= 0),
        }
    validate(result)
    return result


def passes(result, arm):
    deltas = result["comparisons"]
    return (deltas[arm + "_added"]["delta"] > 0 and deltas[arm + "_vs_diag"]["delta"] > 0
            and result["refit"][arm + "_added"][0] > 0 and all(result["screen"][arm].values())
            and (arm != "graph" or deltas["graph_vs_direct"]["delta"] > 0))


def validate(result):
    """Reject unexpected fields, denominators and inconsistent aggregate arithmetic."""
    def exact(row, fields):
        check(type(row) is dict and set(row) == set(fields), "Unexpected result fields")

    def scalar(v, lo=-1, hi=1):
        check(type(v) in (int, float) and isfinite(v) and lo <= v <= hi, "Invalid number")

    def bounds(v):
        check(type(v) is list and len(v) == 2, "Expected interval")
        for n in v:
            scalar(n)
        check(v[0] <= v[1], "Reversed limits")

    def near(a, b):
        check(abs(a - b) <= 1.6e-8, "Inconsistent aggregate")

    exact(result, ("sample", "models", "comparisons", "weights", "refit", "screen",
                   "sensitivity", "reassignment"))
    check(result["sample"] == SIZE and all(type(x) is int for x in result["sample"].values()),
          "Unexpected population")
    models, contrasts = result["models"], result["comparisons"]
    exact(models, MODELS)
    for row in models.values():
        exact(row, ("points", "auc", "equal_site", "ap"))
        scalar(row["points"], 0, SIZE["pairs"])
        check((2 * row["points"]) % 1 == 0, "Invalid pair credit")
        for field in ("auc", "equal_site", "ap"):
            scalar(row[field], 0, 1)
            if field != "auc":
                check(round(row[field], 3) == row[field], "Unexpected precision")
        near(row["auc"], row["points"] / SIZE["pairs"])
    exact(contrasts, COMPARISONS)
    for k, (a, b) in COMPARISONS.items():
        row = contrasts[k]
        exact(row, ("delta", "fixed_95"))
        scalar(row["delta"])
        bounds(row["fixed_95"])
        near(row["delta"], (models[a]["points"] - models[b]["points"]) / SIZE["pairs"])
    exact(result["refit"], (*CONTRASTS, "unscaled_rare"))
    for k, limits in result["refit"].items():
        bounds(limits)
        near(sum(limits) / 2, contrasts[k]["delta"])
    exact(result["weights"], WEIGHTS)
    for row in result["weights"].values():
        exact(row, ("anchor", "direct", "delta", "fixed_95"))
        for k in ("anchor", "direct"):
            scalar(row[k], 0, 1)
        scalar(row["delta"])
        near(row["delta"], row["direct"] - row["anchor"])
        bounds(row["fixed_95"])
    for weight, a, b in (("zero", "common", "unscaled"), ("one", "anchor", "direct")):
        near(result["weights"][weight]["anchor"], models[a]["auc"])
        near(result["weights"][weight]["direct"], models[b]["auc"])
    exact(result["sensitivity"], VARIANTS)
    for row in result["sensitivity"].values():
        exact(row, CONTRASTS)
        for x in row.values():
            scalar(x)
        near(row["graph_added"] - row["direct_added"], row["graph_vs_direct"])
    exact(result["reassignment"], SHUFFLES)
    for row in result["reassignment"].values():
        exact(row, CHALLENGERS)
        for x in row.values():
            scalar(x, .001, 1)
            check(round(x, 3) == x, "Unexpected reassignment rate")
    exact(result["screen"], CHALLENGERS)
    for row in result["screen"].values():
        exact(row, ("ap_nondecreasing", "equal_site_nondecreasing"))
        check(all(type(x) is bool for x in row.values()), "Expected screen flags")
