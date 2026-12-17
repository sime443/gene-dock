"""V3.6 descriptive transport checks on the unchanged V3.5 ranking models."""

from .. import ROOT
from ..robustness import ALL, STUDIES

OUT = ROOT / "shift" / "results"
COMPARISONS = {
    "adaptive_anchor": ("adaptive", "anchor"),
    "adaptive_reference": ("adaptive", "reference"),
    "genes_anchor": ("genes", "anchor"),
    "gene_physical_genes": ("gene_physical", "genes"),
}
CLINICAL = ("missing_outcome", "missing_calls", "age", "age_missing", "female")
METRICS = ("median_hits", "unmapped", "mixed", "positive", *CLINICAL)
BANDS = ("both", "one", "neither")
