"""V3.5 retrospective selection diagnostics. No new prediction models."""
from .. import ROOT
from ..adaptive import ARMS, CODES

OUT = ROOT / "robustness" / "results"
STUDIES = (*CODES, "CPTAC_LUAD", "CPTAC_PAAD")
POLICIES = ("reference", "adaptive", "guarded", "restricted")
ALL = (*ARMS, *POLICIES)
CONTRASTS = {
    "guarded_adaptive": ("guarded", "adaptive"),
    "restricted_adaptive": ("restricted", "adaptive"),
    "guarded_anchor": ("guarded", "anchor"),
    "restricted_anchor": ("restricted", "anchor"),
    "adaptive_anchor": ("adaptive", "anchor"),
    "adaptive_reference": ("adaptive", "reference"),
    "guarded_reference": ("guarded", "reference"),
    "restricted_reference": ("restricted", "reference"),
    "guarded_genes": ("guarded", "genes"),
    "restricted_genes": ("restricted", "genes"),
}
