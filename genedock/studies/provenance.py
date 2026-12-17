"""Private accounting for rows observed during a local MAF import."""

from hashlib import sha256
import json
import re


STATES = ("no_row", "filtered_only", "missing_symbol", "retained")
_FIELDS = ("filtered_rows", "missing_symbol_rows", "retained_rows")
_ERROR = "Check import.json and the converted tables. If either changed, repeat the import."


def _digest(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value)


def valid_summary(meta):
    counts = meta["import_counts"]
    return (_digest(meta["import_sha256"]) and type(counts) is dict and counts.keys() == set(STATES)
            and all(type(v) is int and v >= 0 for v in counts.values())
            and 1 <= sum(counts.values()) <= 999999)


def document(code, roster_sha256, maf_sha256, participants_sha256, hits_sha256, observations):
    """Return deterministic bytes and the disjoint person counts pinned in study.json."""
    counts = dict.fromkeys(STATES, 0)
    by_outcome = {name: counts.copy() for name in ("negative", "positive")}
    rows = dict.fromkeys(_FIELDS, 0)
    records = {}
    for pid, label, distinct, values in observations:
        filtered, missing, kept = values
        if (not all(type(x) is int and x >= 0 for x in values)
                or kept < distinct or bool(kept) != bool(distinct)):
            raise ValueError(_ERROR)
        state = ("retained" if kept else "missing_symbol" if missing
                 else "filtered_only" if filtered else "no_row")
        counts[state] += 1
        by_outcome["positive" if label else "negative"][state] += 1
        entry = dict(zip(_FIELDS, values, strict=True))
        for key, value in entry.items():
            rows[key] += value
        records[pid] = dict(state=state, distinct_hits=distinct, **entry)
    if not (_digest(roster_sha256) and _digest(maf_sha256) and sum(rows.values())):
        raise ValueError(_ERROR)
    record = dict(schema=1, project=code, coverage="unknown", roster_sha256=roster_sha256,
                  maf_sha256=maf_sha256, participants_sha256=participants_sha256,
                  hits_sha256=hits_sha256, counts=counts, by_outcome=by_outcome,
                  rows=rows, records=records)
    return (json.dumps(record, indent=2) + "\n").encode("ascii"), counts


def verify(raw, meta, people, hits):
    """Bind the ledger to the exact converted tables before sealing and again at use."""
    if sha256(raw).hexdigest() != meta["import_sha256"]:
        raise ValueError(_ERROR)
    try:
        data = json.loads(raw)
        records = data["records"]
        def observations():
            for pid, (_, label) in sorted(people.items()):
                values = [records[pid][field] for field in _FIELDS]
                yield pid, label, len(hits[pid]), values
        expected, counts = document(meta["project"], data["roster_sha256"], data["maf_sha256"],
                                    meta["participants_sha256"], meta["hits_sha256"], observations())
    except (KeyError, TypeError, ValueError, RecursionError):
        raise ValueError(_ERROR) from None
    if expected != raw or counts != meta["import_counts"]:
        raise ValueError(_ERROR)
