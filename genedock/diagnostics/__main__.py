"""Check or rerun the post hoc Gene Dock V3.2 comparison."""

import argparse
import os
from pathlib import Path
import sqlite3

from .. import check, destination, load
from ..adaptive.preflight import separate_roots
from ..studies.workspace import write_new
from .results import OUT, render, verify


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("verify", help="Check the V3.1 and V3.2 aggregate files")
    forms = commands.add_parser("tables", help="Regenerate the offline report and data tables")
    forms.add_argument("output", type=Path)
    analysis = commands.add_parser("run", help="Refit V3.2 and check against the reference")
    analysis.add_argument("inputs", type=Path)
    analysis.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "run":
            separate_roots(args.inputs, args.output)
        count = verify()
        if args.action == "verify":
            print(f"Verified {count} diagnostic outputs and the frozen series.")
            return
        check(not any(p.is_symlink() for p in args.output.absolute().parents),
              "Choose a new external directory without links.")
        target = destination(args.output)
        data = load(OUT / "summary.json")
        if args.action == "run":
            from .analysis import run
            recomputed = run(args.inputs)
            check(data == recomputed, "Results differ from the reference. No outputs written.")
            data = recomputed
            print("Recomputed results match the reference.")
        write_new(target, render(data))
        print(f"Wrote {count} diagnostic files.")
    except (OSError, sqlite3.Error, KeyError):
        parser.error("Check the pinned files, external paths and permissions.")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
