"""V3.2 retrospective diagnostics. No model selection or participant exports."""

from .. import ROOT, check, load, sha

BASE = ROOT / "diagnostics"
OUT = BASE / "results"
CODES = ("LUAD", "COAD", "PRAD", "OV", "PAAD", "COAD_READ")
ARMS = ("anchor", "direct", "diagonal", "raw_blend", "genes", "path", "path_diag",
        "graph", "graph_diag", "physical", "dependency", "hybrid", "quarter", "half",
        "fit_only", "seen", "trim_anchor", "trim_path", "trim_graph")
COMPARISONS = {
    "propagation": ("graph", "path"),
    "total": ("graph", "direct"),
    "fallback": ("raw_blend", "direct"),
    "replace_genes": ("path", "raw_blend"),
    "partial_walk": ("hybrid", "raw_blend"),
    "replace_after_walk": ("graph", "hybrid"),
    "direct_gain": ("direct", "anchor"),
    "path_gain": ("path", "anchor"),
    "graph_gain": ("graph", "anchor"),
    "gene_gain": ("genes", "anchor"),
    "direct_links": ("direct", "diagonal"),
    "path_links": ("path", "path_diag"),
    "graph_links": ("graph", "graph_diag"),
    "physical_only": ("physical", "path"),
    "dependency_only": ("dependency", "path"),
    "physical_gain": ("physical", "anchor"),
    "dependency_gain": ("dependency", "anchor"),
    "hybrid_gain": ("hybrid", "anchor"),
    "quarter_gain": ("quarter", "anchor"),
    "half_gain": ("half", "anchor"),
    "fit_shift": ("fit_only", "anchor"),
    "held_out_term": ("graph", "fit_only"),
    "seen_term": ("seen", "fit_only"),
    "unseen_term": ("graph", "seen"),
    "trim_propagation": ("trim_graph", "trim_path"),
    "trim_gain": ("trim_graph", "trim_anchor"),
    "trim_path_gain": ("trim_path", "trim_anchor"),
}


def design():
    check(sha(BASE / "design.json") == "ee29ea6f1987dde28d484ad226a4ca5c0a0bcf4aa6ba9afc1cd58e779f381404"
          and sha(BASE / "sensitivity.json") == "22cec3e9f9834f47c20dfb4de8b7fbb450c1d531aed905f47e0b02fd309854e9", "Unexpected diagnostic design")
    plan = load(BASE / "design.json")
    extra = load(BASE / "sensitivity.json")
    check(tuple(plan["analyses"]) == CODES and tuple(plan["arms"]) + tuple(extra["arms"]) == ARMS,
          "Design is inconsistent")
    return plan, extra
