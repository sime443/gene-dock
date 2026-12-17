"""Expose the support status at the terminal, without printing study labels."""
import csv
import io

from .. import check


def coverage_notice(files):
    rows = list(csv.DictReader(io.StringIO(files["coverage.csv"])))
    check(len(rows) == 1, "Expected one local coverage row.")
    row = rows[0]
    total = int(row["pairs"])
    active = int(row["supported_pairs"])
    check(0 <= active <= total and total > 0, "Invalid pair coverage.")
    if active == 0:
        return (f"Selection unavailable. All {total:,} pairs used baseline fallback. "
                "Interpret only the fixed models.")
    if active < total:
        return (f"Partial fallback. {active:,} of {total:,} pairs supported selection. "
                "Remaining pairs used baseline.")
    return f"Selection supported on all {total:,} pairs."
