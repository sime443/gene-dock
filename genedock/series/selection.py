"""Assemble one profile per case in memory. Export aggregate flow counts only."""

import csv
import gzip
import io
import re
from collections import defaultdict
from dataclasses import dataclass

from .. import check
from ..cohort import CODING
from ..studies.inputs import assemble
from . import design
from .sources import read_project

_SAMPLE = re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]")
_TAG = re.compile(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]-[0-9]{2}[A-Z]-[A-Z0-9]{4}-[A-Z0-9]{2}")
_PATTERN = re.compile(r"Pattern [2-5]")


def rows(raw):
    with gzip.open(io.BytesIO(raw), "rt", encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t", strict=True)
        check(table.fieldnames and len(set(table.fieldnames)) == len(table.fieldnames),
              "Unexpected header")
        for row in table:
            check(None not in row and None not in row.values(), "Unexpected row width")
            yield row


def outcome(row, rule):
    fields = rule["fields"]
    if len(fields) == 2:
        values = [row[field] for field in fields]
        if not all(_PATTERN.fullmatch(x) for x in values):
            return None
        value = sum(int(x[-1]) for x in values)
    else:
        value = row[fields[0]]
    if value in rule["positive"]:
        return 1
    if value in rule["negative"]:
        return 0
    return None


@dataclass
class Selection:
    people: dict
    hits: dict
    flow: dict

    def cohort(self, network):
        return assemble(self.people, self.hits, network)


def select(code, clinical, calls):
    plan = design()
    study = plan["questions"][code]
    rule = plan["rules"][study["rule"]]
    records, primary, allowed, known = set(), set(), set(), set()
    samples, statuses = {}, defaultdict(set)
    for row in clinical:
        key, pid = row["sample"], row["submitter_id"]
        check(row["project_id.project"] == "TCGA-" + code and key[:12] == pid
              and key not in records, "Inconsistent or repeated clinical sample")
        records.add(key)
        if not (_SAMPLE.fullmatch(key) and row["sample_type.samples"] == "Primary Tumor"):
            continue
        primary.add(pid)
        if row["prior_treatment.diagnoses"] != "No":
            continue
        if study["morphology"] and row["morphology.diagnoses"] not in study["morphology"]:
            continue
        allowed.add(pid)
        label = outcome(row, rule)
        if label is None:
            continue
        statuses[pid].add(label)
        known.add(pid)
        samples[key] = pid
    check(all(len(v) == 1 for v in statuses.values()), "Conflicting outcomes within a case")
    choices, coding = defaultdict(set), defaultdict(set)
    for row in calls:
        key, tag = row["sample"], row["Tumor_Sample_Barcode"]
        if key not in samples or not tag:
            continue
        check(_TAG.fullmatch(tag) and tag[:16] == key, "Inconsistent tumour aliquot")
        choices[samples[key]].add(tag)
        if row["gene"] and not CODING.isdisjoint(row["effect"].split(";")):
            coding[tag].add(row["gene"])
    people = {pid: (pid[5:7], next(iter(statuses[pid]))) for pid in choices}
    hits = {pid: coding[min(tags)] for pid, tags in choices.items()}
    return Selection(people, hits, dict(primary=len(primary), allowed=len(allowed),
                                       known=len(known), eligible=len(people),
                                       positive=sum(y for _, y in people.values())))


def read_selection(folder, code):
    data = read_project(folder, code)
    return select(code, rows(data[f"TCGA-{code}.clinical.tsv.gz"]),
                  rows(data[f"TCGA-{code}.somaticmutation_wxs.tsv.gz"]))
