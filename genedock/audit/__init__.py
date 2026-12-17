"""V3.7 retrospective record audit for the unchanged TCGA ovarian evaluation."""

from .. import ROOT

OUT = ROOT / "audit" / "results"
RUNS = ("original", "held_out", "refitted", "reselected")
GROUPS = ("all", "largest", "others")
POLICIES = ("adaptive", "reference")
MODELS = (*POLICIES, "anchor")
STAGES = ("classified", "matched", "mapped", "mixed", "scored")
