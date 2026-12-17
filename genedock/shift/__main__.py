"""Gene Dock V3.6 | Examine differences between sites on frozen V3.5 models."""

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
        print(f"Verified {verify()} site comparison files and the preceding studies.")
        return
    inputs = {"demo": (), "study": ("inputs",), "tables": (), "run": ("tcga", "cptac")}[args.action]
    separate_roots(*(getattr(args,k) for k in inputs), args.output)
    out = destination(args.output)
    if args.action in ("demo","study"):
        from .local import run
        files = run(args.code.upper(), getattr(args, "inputs", None))
        from ..studies.notice import coverage_notice
        status = coverage_notice(files)
        write_new(out, files)
        print(status)
        if args.action == "demo":
            print("Fictional rehearsal only. All codes use the same synthetic profiles.")
        print("Open index.html. Keep the complete output folder private.")
        return
    verify()
    data = frozen()
    if args.action == "run":
        from .run import compute
        from .results import intake_counts
        counts = {}
        result = compute(args.tcga, args.cptac, jobs=args.jobs, intake=counts)
        check(counts == intake_counts(), "Outcome counts differ from the reference.")
        check(result == data, "Computed results differ from the reference. No files written.")
        data = result
    write_new(out, render(data))
    print("Rebuilt the V3.6 site comparisons.")


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(prog="python -m genedock.shift", description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    for key, help_text in (("verify","Verify the eight saved comparisons and prior releases"),
                           ("tables","Rebuild frozen tables and report without fitting"),
                           ("run","Refit and compare the pinned TCGA and CPTAC-3 data"),
                           ("demo","Rehearse locally using fictional data"),
                           ("study","Analyse a sealed local study without reference scores")):
        cmd = sub.add_parser(key, help=help_text)
        if key in ("demo","study"):
            cmd.add_argument("code")
        if key == "study":
            cmd.add_argument("inputs", type=Path)
        if key == "run":
            cmd.add_argument("tcga", type=Path)
            cmd.add_argument("cptac", type=Path)
            cmd.add_argument("--jobs", choices=(1,2,3,4), type=int, default=1)
        if key != "verify":
            cmd.add_argument("output", type=Path)
    try:
        execute(parser.parse_args())
    except ImportError:
        parser.error("Install the numerical dependencies to run an analysis.")
    except (OSError, sqlite3.Error, KeyError, RuntimeError, UnicodeError, OverflowError):
        parser.error("Check the external study folders and input formats.")
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
