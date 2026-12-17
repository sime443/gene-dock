"""Validate and publish only the fixed, aggregate ovarian comparison. Standard library only."""

import hashlib
import json

from .. import check
from ..adaptive.results import count, keys, number, points
from ..robustness.results import frozen as previous_scores
from ..series.results import csv_text
from ..shift.results import frozen as previous_sites, intake_counts, verify as previous_verify
from . import GROUPS, MODELS, OUT, POLICIES, RUNS, STAGES

PIN = "d3f84e248c9a0acd947fcb8abd349fedd4f124ce0c28481f723dedf9f40f9733"
FLOW = ("people", "positive", "negative", "sites", "sites_with_both_labels", "opposite_label_pairs")
REASONS = ("absent_from_sample_and_barcode", "blank_tag_gene_effect", "other_specimen_type_only")
INTAKE = ("known", "matched", "unmatched", *REASONS, "dual_aliquot", "changed_mapped_gene_set",
          "median_jaccard_in_dual")
COUNTS = ("people", "dual_people", "pairs", "pairs_with_dual")
DELTAS = ("adaptive_minus_reference", "adaptive_minus_anchor")


def _check_intake(data, old):
    intake = data["intake"]
    keys(intake, INTAKE)
    for k in INTAKE[:-1]:
        count(intake[k])
    number(intake["median_jaccard_in_dual"], 0, 1)
    check(intake["known"] == intake["matched"] + intake["unmatched"]
          and intake["unmatched"] == sum(intake[k] for k in REASONS)
          and 0 < intake["dual_aliquot"] <= intake["matched"]
          and intake["changed_mapped_gene_set"] <= intake["dual_aliquot"],
          "Invalid record counts")
    count(data["allowed"])
    target = previous_sites()["OV"]["profiles"]["target"]
    check((data["allowed"], intake["known"], intake["matched"]) ==
          (target["allowed"], target["known"], target["eligible"]), "V3.6 intake changed")
    stages = data["stages"]
    keys(stages, STAGES)
    prior = None
    for stage in STAGES:
        row = stages[stage]
        keys(row, FLOW)
        for value in row.values():
            count(value)
        check(row["people"] == row["positive"] + row["negative"]
              and 0 < row["sites_with_both_labels"] <= row["sites"] <= row["people"]
              and row["sites_with_both_labels"] <= row["opposite_label_pairs"]
              <= row["positive"] * row["negative"], "Inconsistent stage")
        check(prior is None or all(row[k] <= prior[k] for k in FLOW), "Population increased")
        prior = row
    classes = intake_counts()["OV"]
    for stage, suffix in (("classified", "known"), ("matched", "matched")):
        check(all(stages[stage][k] == classes[k+"_"+suffix] for k in ("positive", "negative")),
              "Outcome counts disagree with V3.6")
    scored = stages["scored"]
    check(stages["mapped"] == stages["matched"]
          and target["mixed"] == round(stages["mixed"]["people"]/intake["matched"], 7)
          and scored["sites"] == scored["sites_with_both_labels"] == old["sites"]
          and scored["opposite_label_pairs"] == stages["mixed"]["opposite_label_pairs"] == old["pairs"]
          and scored["people"] == old["people"], "Scored population changed")


def _score(row):
    keys(row, (*COUNTS, "points", "auroc", *DELTAS))
    for k in COUNTS:
        count(row[k])
    n = row["pairs"]
    check(0 < row["people"] <= 2*n and row["dual_people"] <= row["people"]
          and row["pairs_with_dual"] <= n
          and row["dual_people"] <= 2 * row["pairs_with_dual"]
          and bool(row["dual_people"]) == bool(row["pairs_with_dual"]), "Invalid pair count")
    totals = row["points"]
    keys(totals, MODELS)
    keys(row["auroc"], MODELS)
    for k in MODELS:
        points(totals[k], n)
        number(row["auroc"][k], 0, 1)
        check(row["auroc"][k] == round(totals[k]/n, 7), "Incorrect AUROC")
    for k, model in zip(DELTAS, ("reference", "anchor"), strict=True):
        number(row[k], -1, 1)
        check(row[k] == round((totals["adaptive"]-totals[model])/n, 7), "Incorrect AUROC change")


def validate(data):
    keys(data, ("study", "allowed", "stages", "intake", "runs", "common", "choice_changes"))
    check(data["study"] == "OV", "Unexpected study")
    old = previous_scores()["OV"]
    _check_intake(data, old)
    common = data["common"]
    keys(common, ("people", "pairs", "sites", "changed_mixed_status"))
    for v in common.values():
        count(v)
    check(common["changed_mixed_status"] == 0 and
          all(common[k] == old[k] for k in ("people", "pairs", "sites")), "Common study group changed")
    keys(data["choice_changes"], POLICIES)
    for entry in data["choice_changes"].values():
        keys(entry, ("sites", "largest"))
        count(entry["sites"])
        check(type(entry["largest"]) is bool
              and 0 <= entry["sites"] - int(entry["largest"]) < common["sites"],
              "Invalid changed choices")
    runs = data["runs"]
    keys(runs, RUNS)
    base = runs["original"]
    for run in RUNS:
        rows = runs[run]
        keys(rows, GROUPS)
        for group in GROUPS:
            _score(rows[group])
            check(all(rows[group][k] == base[group][k] for k in COUNTS), "Pair exposures changed")
        check(all(rows["all"][k] == rows["largest"][k] + rows["others"][k] for k in COUNTS)
              and all(rows["all"]["points"][m] == rows["largest"]["points"][m]
                      + rows["others"]["points"][m] for m in MODELS), "Site totals disagree")
    check(base["all"]["people"] == common["people"] and base["all"]["pairs"] == common["pairs"]
          and base["all"]["dual_people"] <= data["intake"]["dual_aliquot"]
          and base["largest"]["pairs"] == old["largest_pairs"], "Original exposure changed")
    for k in MODELS:
        check(base["all"]["points"][k] == old["models"][k]["points"] and
              base["largest"]["points"][k] == old["models"][k]["largest"], "Original score changed")
    for key, entry in data["choice_changes"].items():
        for group, changed in (("largest", entry["largest"]),
                               ("others", entry["sites"]-int(entry["largest"]))):
            if not changed:
                check(runs["refitted"][group]["points"][key] ==
                      runs["reselected"][group]["points"][key], "Score changed without a new choice")
    for group in GROUPS:
        check(runs["refitted"][group]["points"]["anchor"] ==
              runs["reselected"][group]["points"]["anchor"], "Reselection affected the fixed model")


def tables(data):
    validate(data)
    flow = [("stage", *FLOW)]
    for stage in STAGES:
        flow.append((stage, *(data["stages"][stage][k] for k in FLOW)))
    intake = [("study", "allowed", *INTAKE),
              (data["study"], data["allowed"], *(data["intake"][k] for k in INTAKE))]
    choices = [("selector", "scoring_sites", "changed_sites", "changed_at_largest")]
    for k in POLICIES:
        entry = data["choice_changes"][k]
        choices.append((k, data["common"]["sites"], entry["sites"], int(entry["largest"])))
    scores = [("run", "group", *COUNTS, *(k+"_points" for k in MODELS),
               *(k+"_auroc" for k in MODELS), "net_points_vs_reference",
               "net_points_vs_anchor", *DELTAS)]
    for run in RUNS:
        for group in GROUPS:
            row = data["runs"][run][group]
            p = row["points"]
            scores.append((run, group, *(row[k] for k in COUNTS), *(p[k] for k in MODELS),
                           *(row["auroc"][k] for k in MODELS), p["adaptive"]-p["reference"],
                           p["adaptive"]-p["anchor"], *(row[k] for k in DELTAS)))
    return {"flow.csv": csv_text(flow), "intake.csv": csv_text(intake),
            "comparisons.csv": csv_text(scores), "choices.csv": csv_text(choices)}


def frozen():
    raw = (OUT/"summary.json").read_bytes()
    check(hashlib.sha256(raw).hexdigest() == PIN, "Unexpected ovarian record audit")
    return json.loads(raw)


def render(data):
    from .report import html
    files = tables(data)
    text = json.dumps(data, indent=2, allow_nan=False) + "\n"
    check(hashlib.sha256(text.encode()).hexdigest() == PIN, "Ovarian audit differs from reference")
    return {"summary.json": text, **files, "index.html": html(data)}


def verify():
    previous_verify()
    files = render(frozen())
    check({p.name for p in OUT.iterdir()} == set(files), "Unexpected record audit files")
    for name, text in files.items():
        p = OUT / name
        check(p.is_file() and not p.is_symlink() and p.stat().st_nlink == 1 and
              p.read_bytes() == text.encode(), "Unexpected record audit file")
    return len(files)
