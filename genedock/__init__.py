"""Shared utilities and the locked breast benchmark input contract."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILES = (
    "TCGA-BRCA.somaticmutation_wxs.tsv.gz",
    "TCGA-BRCA.somaticmutation_wxs.tsv.json",
    "data_clinical_patient.txt",
    "data_clinical_sample.txt",
)
ARMS = ("anchor", "direct", "graph", "diagonal")
CONTRASTS = {
    "direct_added": ("direct", "anchor"),
    "graph_added": ("graph", "anchor"),
    "graph_vs_direct": ("graph", "direct"),
    "direct_vs_diag": ("direct", "diagonal"),
    "graph_vs_diag": ("graph", "diagonal"),
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    with Path(path).open("r", encoding="utf-8") as stream:
        return json.load(stream)


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def sources():
    public = ROOT / "inputs.json"
    check(sha(public) == "062a6305aae6f0b280af2d0454404827f6615dea8d5033990a2704ba04b8859b", "Unexpected input catalog")
    records = load(public)
    check(tuple(records) == FILES, "Unexpected input list")
    return records


def input_guard(path):
    folder = Path(path)
    check(folder.is_dir() and not folder.is_symlink() and not folder.resolve().is_relative_to(ROOT),
          "Use an external directory for inputs")
    check({p.name for p in folder.iterdir()} == set(FILES), "Expected exactly four source files")
    for name, meta in sources().items():
        item = folder / name
        check(item.is_file() and not item.is_symlink() and item.stat().st_size == meta["bytes"]
              and sha(item) == meta["sha256"], "Source verification failed")
    meta = load(folder / FILES[1])
    check(meta["assembly"] == "hg38" and meta["cohort"] == "GDC TCGA Breast Cancer (BRCA)",
          "Unexpected assembly or study")
    return folder.resolve()


def destination(path):
    target = Path(path)
    check(not target.exists() and not target.is_symlink() and not target.resolve().is_relative_to(ROOT),
          "Choose a new destination outside this repository")
    return target.resolve()


def rng(*keys):
    import numpy as np
    return np.random.default_rng([638042, *keys])
