"""Exploratory nested site-out comparisons and degree-preserving network controls."""

from .. import ROOT, check, load, sha
from ..diagnostics import CODES

BASE = ROOT / "adaptive"
OUT = BASE / "results"
ARMS = ("anchor", "genes", "path", "direct", "quarter", "physical", "dependency",
        "graph", "hybrid", "gene_physical", "gene_dependency", "squared", "gene_squared")
REFERENCE = ARMS[:4]
POLICIES = ("reference", "adaptive")
DRAWS = 19
DESIGN_SHA = "150b38f071b41b8518f370b0d498a0dc334773a6729aeb321a5bbbd9d93a7424"


def design():
    path = BASE / "design.json"
    check(sha(path) == DESIGN_SHA, "Unexpected adaptive design")
    check(sha(BASE / "external.json") ==
          "326c5b47c73ead0213320d7a4b75c261d5911119717ffbce32005af1bb4921c0"
          and sha(BASE / "inputs.json") ==
          "0060a5d862c1f4f7171d4415d6b845cea033b29c0651892429eb01fa5372b741",
          "Unexpected external design or inputs")
    obj = load(path)
    check(tuple(obj["candidates"]) == ARMS and tuple(obj["reference_menu"]) == REFERENCE
          and tuple(obj["studies"]) == CODES, "Inconsistent analysis list")
    return obj

COMPARISONS = {
    "primary": ("adaptive", "reference"),
    "adaptive_base": ("adaptive", "anchor"),
    "adaptive_graph": ("adaptive", "graph"),
    "reference_base": ("reference", "anchor"),
    "graph_base": ("graph", "anchor"),
    "physical_vs_dependency": ("physical", "dependency"),
    "squared_effect": ("squared", "graph"),
    "squared_base": ("squared", "anchor"),
    "hybrid_effect": ("hybrid", "graph"),
    "hybrid_genes": ("hybrid", "genes"),
    "retain_physical": ("gene_physical", "physical"),
    "retain_dependency": ("gene_dependency", "dependency"),
    "retain_squared": ("gene_squared", "squared"),
    "hybrid_squared_effect": ("gene_squared", "hybrid"),
    "hybrid_squared_base": ("gene_squared", "anchor"),
}
