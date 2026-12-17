"""Case-level intake checks. Site keys stay in memory and never enter a summary."""

import csv
from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
import os
import stat

from .. import check
from ..adaptive import external_inputs as external
from ..adaptive.preflight import separate_roots
from ..series import PROJECTS, design, sources
from ..series.selection import _SAMPLE, outcome, rows

_AGE = "age_at_earliest_diagnosis_in_years.diagnoses.xena_derived"
_GENDER = "gender.demographic"
_ERROR = "Clinical intake and verified selection disagree."


@dataclass
class _Counts:
    allowed: int = 0
    known: int = 0
    eligible: int = 0
    classified_one: int = 0
    matched_one: int = 0
    age_n: int = 0
    years: Decimal = Decimal(0)
    gender_n: int = 0
    female_n: int = 0


def _ratio(total, n):
    return float(total / n) if n else None


def summarise(parts):
    """Pool counts before division. Missing or unclassifiable outcomes use allowed
    people, absent usable calls use known outcomes, and case mix uses eligible people.
    """
    parts = tuple(parts)
    def total(field):
        return sum(getattr(item, field) for item in parts)

    a, k, n = total("allowed"), total("known"), total("eligible")
    age_n, gender_n = total("age_n"), total("gender_n")
    check(0 <= k <= a and 0 <= n <= k and 0 <= age_n <= n
          and 0 <= total("female_n") <= gender_n <= n, _ERROR)
    return dict(allowed=a, known=k, eligible=n, missing_outcome=_ratio(a-k, a),
                missing_calls=_ratio(k-n, k), age=_ratio(total("years"), age_n),
                age_missing=_ratio(n-age_n, n), female=_ratio(total("female_n"), gender_n))


def _demographics(row):
    raw = row[_AGE].strip()
    try:
        age = Decimal(raw) if raw else None
    except InvalidOperation:
        raise ValueError("Invalid clinical age.") from None
    check(age is None or (age.is_finite() and age >= 0), "Invalid clinical age.")
    gender = row[_GENDER].strip().lower()
    return age, gender if gender in ("female", "male") else None


def _profile(code, clinical, selected, *, pooled=False):
    """Mirror the locked V3.5 intake rules. Count each person once, including
    those who never reach the model. Take the final roster from V3.5 itself.
    """
    plan = design()
    study = plan["questions"][code]
    rule = plan["rules"]["N" if pooled else study["rule"]]
    seen, allowed, labels, case_mix = set(), {}, {}, {}
    for row in clinical:
        key, pid = row["sample"], row["submitter_id"]
        check(key.strip() and key not in seen, _ERROR)
        seen.add(key)
        if pooled:
            check(row["project_id.project"] == "CPTAC-3", _ERROR)
            if not (external._STUDIES.get((row["primary_site"], row["morphology.diagnoses"])) == code
                    and row["sample_type.samples"] == "Primary Tumor"
                    and row["tumor_descriptor.samples"] == "Primary"
                    and row["diagnosis_pathologically_confirmed.samples"] == "Yes"
                    and row["diagnosis_is_primary_disease.diagnoses"] == "True"):
                continue
            site = "external"
        else:
            check(row["project_id.project"] == "TCGA-" + code and key[:12] == pid, _ERROR)
            if not (_SAMPLE.fullmatch(key) and row["sample_type.samples"] == "Primary Tumor"
                    and row["prior_treatment.diagnoses"] == "No"
                    and (not study["morphology"] or row["morphology.diagnoses"] in study["morphology"])):
                continue
            site = pid[5:7]
        check(pid.strip() and allowed.setdefault(pid, site) == site, _ERROR)
        label = outcome(row, rule)
        if label is None:
            continue
        check(labels.setdefault(pid, label) == label, _ERROR)
        if pid in selected.people:
            values = _demographics(row)
            check(case_mix.setdefault(pid, values) == values, _ERROR)

    check(selected.people.keys() == case_mix.keys()
          and selected.flow["eligible"] == len(selected.people)
          and selected.flow["positive"] == sum(y for _, y in selected.people.values()), _ERROR)
    if not pooled:
        check((len(allowed), len(labels)) == (selected.flow["allowed"], selected.flow["known"]), _ERROR)
    counts = defaultdict(_Counts)
    for pid, site in allowed.items():
        part = counts[site]
        part.allowed += 1
        part.known += int(pid in labels)
        part.classified_one += int(labels.get(pid) == 1)
        if pid not in case_mix:
            continue
        check(selected.people[pid] == (site, labels[pid]), _ERROR)
        part.eligible += 1
        part.matched_one += labels[pid]
        age, gender = case_mix[pid]
        if age is not None:
            part.age_n += 1
            part.years += age
        if gender:
            part.gender_n += 1
            part.female_n += int(gender == "female")
    return dict(counts)


def _external_clinical(folder):
    """Read the same clinical bytes verified against the original CPTAC catalogue."""
    folder = sources._external(folder)
    catalog = external.sources()
    check({p.name for p in folder.iterdir()} == catalog.keys(), _ERROR)
    data = {}
    for name, record in catalog.items():
        p = folder / name
        info = p.lstat()
        check(stat.S_ISREG(info.st_mode) and info.st_nlink == 1
              and info.st_size == record["bytes"], _ERROR)
        with p.open("rb") as stream:
            check(os.path.samestat(info, os.fstat(stream.fileno())), _ERROR)
            data[name] = stream.read(record["bytes"] + 1)
    external._verify(data, catalog)
    return data[external._CLINICAL + ".gz"]


def read_profiles(tcga, cptac, selections, targets):
    """Take the verified rosters from read_studies and recheck both snapshots."""
    separate_roots(tcga, cptac)
    check(set(selections) == set(PROJECTS) and set(targets) == set(external._STUDIES.values()), _ERROR)
    profiles = {}
    try:
        for code in PROJECTS:
            raw = sources.read_project(tcga, code)[f"TCGA-{code}.clinical.tsv.gz"]
            profiles[code] = _profile(code, rows(raw), selections[code])
        raw = _external_clinical(cptac)
        for code in external._STUDIES.values():
            profiles["CPTAC_" + code] = _profile(code, rows(raw), targets[code], pooled=True)
    except (OSError, KeyError, RuntimeError, EOFError, csv.Error, ValueError):
        raise ValueError(_ERROR) from None
    return profiles
