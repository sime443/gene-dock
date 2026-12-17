"""Opt-in, pinned CPTAC-3 data for two external evaluations."""

import csv
import hashlib
import json
import os
import stat
from concurrent.futures import ThreadPoolExecutor

from .. import check
from ..cohort import CODING
from ..series import design as series_design, sources as series_sources
from ..series.selection import Selection, outcome, rows
from . import BASE

_DIGEST = "0060a5d862c1f4f7171d4415d6b845cea033b29c0651892429eb01fa5372b741"
_URL = "https://gdc.xenahubs.net/download/"
_CLINICAL = "CPTAC-3.clinical.tsv"
_CALLS = "CPTAC-3.somaticmutation_wxs.tsv"
_ERROR = "Invalid CPTAC-3 inputs. Check the four files against adaptive/inputs.json."
_STUDIES = {("Bronchus and lung", "8140/3"): "LUAD", ("Pancreas", "8500/3"): "PAAD"}


def sources():
    """Allow only the original four public Xena objects, including both sidecars."""
    try:
        raw = (BASE / "inputs.json").read_bytes()
    except OSError:
        raise ValueError("Missing CPTAC-3 catalog.") from None
    check(hashlib.sha256(raw).hexdigest() == _DIGEST, "Unexpected CPTAC-3 catalog.")
    catalog = json.loads(raw)
    names = {f"{table}.{ext}" for table in (_CLINICAL, _CALLS) for ext in ("gz", "json")}
    check(catalog.keys() == names and all(x["url"] == _URL + name
                                          for name, x in catalog.items()), _ERROR)
    return catalog


def _verify(data, catalog):
    for name, record in catalog.items():
        body = data[name]
        check(len(body) == record["bytes"] and hashlib.sha256(body).hexdigest() == record["sha256"],
              _ERROR)
    clinical = json.loads(data[_CLINICAL + ".json"])
    calls = json.loads(data[_CALLS + ".json"])
    check(clinical["cohort"] == calls["cohort"] == "GDC CPTAC-3"
          and clinical["version"] == calls["version"] == "04-09-2024"
          and clinical["type"] == "clinicalMatrix" and calls["type"] == "mutationVector"
          and calls["assembly"] == "hg38", _ERROR)


def fetch(destination):
    """Download only on request. Verify the complete snapshot before creating its folder."""
    catalog = sources()
    try:
        target = series_sources._external(destination)
        check(not target.exists(), "Choose a new folder outside this repository.")
        with ThreadPoolExecutor(max_workers=4) as pool:
            data = dict(zip(catalog, pool.map(series_sources._download, catalog.values()),
                            strict=True))
        _verify(data, catalog)
        target.mkdir(mode=0o700, parents=True)
        for name, body in data.items():
            with (target / name).open("xb") as stream:
                stream.write(body)
    except (OSError, RuntimeError, ValueError, KeyError):
        raise ValueError("CPTAC-3 fetch failed. Check connectivity and destination.") from None


def _select(clinical, calls):
    rule = series_design()["rules"]["N"]
    seen, samples, outcomes = set(), {}, {}
    for row in clinical:
        key, pid = row["sample"], row["submitter_id"]
        check(row["project_id.project"] == "CPTAC-3" and key.strip() and key not in seen,
              "Inconsistent or repeated CPTAC-3 sample.")
        seen.add(key)
        study = _STUDIES.get((row["primary_site"], row["morphology.diagnoses"]))
        if not (study and row["sample_type.samples"] == "Primary Tumor"
                and row["tumor_descriptor.samples"] == "Primary"
                and row["diagnosis_pathologically_confirmed.samples"] == "Yes"
                and row["diagnosis_is_primary_disease.diagnoses"] == "True"):
            continue
        label = outcome(row, rule)
        if label is None:
            continue
        check(pid.strip() and outcomes.setdefault(pid, (study, label)) == (study, label),
              "Missing or inconsistent case assignment or conflicting outcomes.")
        samples[key] = pid

    # Select the first complete (barcode, sample) pair regardless of coding status.
    # A later pair cannot rescue a chosen profile with zero coding hits.
    chosen, hits = {}, {}
    for row in calls:
        key, tag = row["sample"], row["Tumor_Sample_Barcode"]
        gene, effect = row["gene"], row["effect"]
        if key not in samples or not (tag.strip() and gene.strip() and effect.strip()):
            continue
        pid, pair = samples[key], (tag, key)
        if pid not in chosen or pair < chosen[pid]:
            chosen[pid], hits[pid] = pair, set()
        if chosen[pid] == pair and not CODING.isdisjoint(effect.split(";")):
            hits[pid].add(gene)

    selections = {}
    for code in _STUDIES.values():
        # The placeholder only satisfies the assembly interface. No site is inferred.
        people = {pid: ("external", outcomes[pid][1]) for pid in chosen if outcomes[pid][0] == code}
        flow = dict(eligible=len(people), positive=sum(y for _, y in people.values()))
        selections[code] = Selection(people, {pid: hits[pid] for pid in people}, flow)
    return selections


def read_external(folder):
    """Verify the exact external snapshot and assemble one in-memory profile per case."""
    catalog = sources()
    try:
        folder = series_sources._external(folder)
        check({p.name for p in folder.iterdir()} == catalog.keys(), _ERROR)
        data = {}
        for name, record in catalog.items():
            path = folder / name
            info = path.lstat()
            check(stat.S_ISREG(info.st_mode) and info.st_nlink == 1
                  and info.st_size == record["bytes"], _ERROR)
            with path.open("rb") as stream:
                check(os.path.samestat(info, os.fstat(stream.fileno())), _ERROR)
                data[name] = stream.read(record["bytes"] + 1)
        _verify(data, catalog)
        return _select(rows(data[_CLINICAL + ".gz"]), rows(data[_CALLS + ".gz"]))
    except (OSError, RuntimeError, ValueError, KeyError, EOFError, csv.Error):
        raise ValueError(_ERROR) from None
