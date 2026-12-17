"""Gene Dock V3.7 | Audit matched records and repeat the frozen ovarian comparison."""

import argparse
import os
from pathlib import Path
import sqlite3

from .. import check, destination
from ..adaptive.preflight import separate_roots
from ..studies.workspace import write_new
from .results import frozen, render, verify


def execute(args):
    if args.action == "verify":
        print(f"Verified {verify()} ovarian record audit files and preceding comparisons.")
        return
    if args.action == "run":
        separate_roots(args.tcga, args.output)
    else:
        separate_roots(args.output)
    out = destination(args.output)
    verify()
    data = frozen()
    if args.action == "run":
        from .run import compute
        result = compute(args.tcga)
        check(result == data, "Recomputed record audit differs from reference. No files written.")
        data = result
    write_new(out, render(data))
    print("Rebuilt the V3.7 ovarian record audit. Open index.html in the output folder.")


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(prog="python -m genedock.audit", description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("verify", help="Verify the aggregate files without fitting")
    sub.add_parser("tables", help="Rebuild from the frozen aggregates").add_argument("output", type=Path)
    run = sub.add_parser("run", help="Recompute all four scenarios from verified TCGA-OV files")
    run.add_argument("tcga", type=Path)
    run.add_argument("output", type=Path)
    try:
        execute(parser.parse_args())
    except ImportError:
        parser.error("Install the numerical dependencies to run an analysis.")
    except (OSError, sqlite3.Error, KeyError, RuntimeError, UnicodeError, OverflowError):
        parser.error("Check the input files, graph and destination permissions.")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
