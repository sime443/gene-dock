"""Verify, reproduce or rebuild the V3.3 retrospective comparisons."""

import argparse
import os
from pathlib import Path
import sqlite3

from .. import check, destination
from ..studies.workspace import write_new
from .preflight import separate_roots
from .results import reference, render, verify


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("verify", help="Check the frozen results and offline reports")
    for name, description in (("tables", "Regenerate the aggregate files"),
                              ("fetch", "Retrieve only the four public CPTAC-3 files"),
                              ("run", "Refit the V3.3 models and check both sets of results")):
        sub = commands.add_parser(name, help=description)
        if name == "run":
            sub.add_argument("--jobs", type=int, default=1, choices=(1, 2, 3, 4))
            sub.add_argument("tcga", type=Path)
            sub.add_argument("cptac", type=Path)
        sub.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "run":
            separate_roots(args.tcga, args.cptac, args.output)
        count = verify()
        if args.action == "verify":
            print(f"Verified {count} adaptive files and the previous studies.")
            return
        check(not any(p.is_symlink() for p in args.output.absolute().parents),
              "Choose a new external directory without links.")
        target = destination(args.output)
        if args.action == "fetch":
            from .external_inputs import fetch
            fetch(target)
            print("Verified four CPTAC-3 inputs.")
            return
        data = reference()
        if args.action == "run":
            from .run import run
            computed = run(args.tcga, args.cptac, jobs=args.jobs)
            check(data == computed, "Results differ from the reference. No outputs written.")
            data = computed
            print("Recomputed results match the reference.")
        write_new(target, render(*data))
        print(f"Wrote {count} adaptive files.")
    except (OSError, sqlite3.Error, KeyError):
        parser.error("Check pinned files, paths and permissions.")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
