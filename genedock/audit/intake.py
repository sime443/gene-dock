"""Count observed matching states before interpreting missing mutation records."""

from collections import Counter, defaultdict
from statistics import median

import numpy as np

from .. import check
from ..cohort import CODING
from ..series.analysis import number
from ..series.selection import _SAMPLE, design, outcome, read_project, rows, select
from ..studies.inputs import assemble


def _classification(clinical):
    plan = design()
    task = plan["questions"]["OV"]
    rule = plan["rules"][task["rule"]]
    people, samples = {}, set()
    for row in clinical:
        key, pid = row["sample"], row["submitter_id"]
        if not (_SAMPLE.fullmatch(key) and row["sample_type.samples"] == "Primary Tumor"
                and row["prior_treatment.diagnoses"] == "No"
                and (not task["morphology"] or row["morphology.diagnoses"] in task["morphology"])):
            continue
        label = outcome(row, rule)
        if label is not None:
            check(people.setdefault(pid, label) == label, "Conflicting outcomes")
            samples.add(key)
    return people, samples


def _audit_rows(calls, samples, missing):
    """Check both identifier fields and require one observable state per absent case."""
    seen, blanks, other = set(), set(), set()
    tags, coding = defaultdict(set), defaultdict(set)
    for row in calls:
        key, tag = row["sample"], row["Tumor_Sample_Barcode"]
        person = key[:12]
        seen.update((person, tag[:12]))
        if person in missing:
            if key in samples and not tag and not row["gene"] and not row["effect"]:
                blanks.add(person)
            elif key[13:15] == "02" and tag[:16] == key and row["gene"] and row["effect"]:
                other.add(person)
            else:
                raise ValueError("Unresolved unmatched record")
        if key in samples and tag:
            tags[person].add(tag)
            if row["gene"] and not CODING.isdisjoint(row["effect"].split(";")):
                coding[tag].add(row["gene"])
    absent = missing - seen
    check(blanks.isdisjoint(other) and absent | blanks | other == missing,
          "Unmatched categories are incomplete or overlap")
    return tags, coding, dict(absent_from_sample_and_barcode=len(absent),
                              blank_tag_gene_effect=len(blanks), other_specimen_type_only=len(other))


def stage(records):
    """Count possible within-site pairs at a stage without assuming anyone has a score."""
    counts = defaultdict(Counter)
    for site, label in records:
        counts[site][label] += 1
    pos = sum(v[1] for v in counts.values())
    neg = sum(v[0] for v in counts.values())
    totals = [v[0] * v[1] for v in counts.values()]
    return dict(people=pos+neg, positive=pos, negative=neg, sites=len(counts),
                sites_with_both_labels=sum(n > 0 for n in totals), opposite_label_pairs=sum(totals))


def read(folder):
    """Verify the pinned group and reconstruct the original roster before reading the graph."""
    data = read_project(folder, "OV")
    clinical = list(rows(data["TCGA-OV.clinical.tsv.gz"]))
    calls = data["TCGA-OV.somaticmutation_wxs.tsv.gz"]
    original = select("OV", clinical, rows(calls))
    known, samples = _classification(clinical)
    check(len(known) == original.flow["known"] and
          all(known.get(k) == v for k, (_, v) in original.people.items()), "Inconsistent roster")
    missing = known.keys() - original.people.keys()
    tags, coding, reasons = _audit_rows(rows(calls), samples, missing)
    check({k: coding[min(v)] for k, v in tags.items()} == original.hits,
          "Original aliquot selection disagrees")
    check(set(map(len, tags.values())) == {1, 2}, "Unexpected number of aliquots")
    alternative = {k: coding[max(v)] for k, v in tags.items()}
    dual = np.array([len(tags[k]) == 2 for k in sorted(original.people)])
    intake = dict(known=len(known), matched=len(tags), unmatched=len(missing), **reasons)
    stages = dict(classified=stage((k[5:7], v) for k, v in known.items()),
                  matched=stage(original.people.values()))
    return original, alternative, dual, intake, stages


def profiles(original, alternative, dual, g):
    """Both orderings use identical people, sites and labels. Keep row identities in memory."""
    a = original.cohort(g)
    b = assemble(original.people, alternative, g)
    check(np.array_equal(a.y, b.y) and np.array_equal(a.site, b.site)
          and min(a.burden.min(), b.burden.min()) > 0, "Different mapped cohorts")
    changed = (a.x != b.x).getnnz(axis=1) > 0
    check(not changed[~dual].any(), "Single-record profile changed")
    shared = a.x.multiply(b.x).getnnz(axis=1)
    similarity = shared / (a.burden + b.burden - shared)
    stats = dict(dual_aliquot=int(dual.sum()), changed_mapped_gene_set=int(changed.sum()),
                 median_jaccard_in_dual=number(median(similarity[dual])))
    return a, b, stats
