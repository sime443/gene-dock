"""Reproduce the Gene Dock 3.1 retrospective comparisons."""

import argparse
import os
from pathlib import Path
import sqlite3

from .. import check, destination, load
from ..adaptive.preflight import separate_roots
from ..studies.workspace import write_new
from . import ANALYSES
from .results import OUT, render, validate, verify
from .sources import fetch


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("verify", help="Check the supplied series without fitting")
    for name, help_text in (("tables", "Rebuild the report from aggregate results"),
                            ("fetch", "Download the 24 pinned public study files"),
                            ("run", "Refit the six-project series offline and compare to release")):
        sub = commands.add_parser(name, help=help_text)
        if name == "run":
            sub.add_argument("inputs", type=Path)
        sub.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "run":
            separate_roots(args.inputs, args.output)
        if args.action == "verify":
            print(f"Verified {verify()} aggregate files.")
            return
        check(not any(p.is_symlink() for p in args.output.absolute().parents),
              "Choose a new external destination without links.")
        path = destination(args.output)
        if args.action == "fetch":
            fetch(path)
            print("Verified all 24 public inputs.")
            return
        verify()
        reference = validate(load(OUT / "summary.json"))
        result = reference
        if args.action == "run":
            from .analysis import run
            result = run(args.inputs, ANALYSES)
            check(result == reference, "Estimates differ from the locked release. No report written.")
            print("All recomputed aggregates match the release.")
        write_new(path, render(result))
        print("Wrote five aggregate files.")
    except (OSError, sqlite3.Error, KeyError):
        parser.error("Cannot read the inputs or create the output. Check files and permissions.")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
