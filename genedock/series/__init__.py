"""Six frozen TCGA datasets and a separate colon-to-rectum transfer check."""

from .. import ROOT, check, load, sha
from .sources import PROJECTS

SERIES = ROOT / "series"
TRANSFER = "COAD_READ"
ANALYSES = (*PROJECTS, TRANSFER)
DESIGN_SHA = "f61e6472ac9f9900a6b5c3aa8d20f59b2454b36ec92ca7bd3995a4a7716fea05"


def design():
    path = SERIES / "design.json"
    check(sha(path) == DESIGN_SHA, "Unexpected series design")
    return load(path)
