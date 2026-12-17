"""Command line for the optional reference graph build."""

import argparse
import sqlite3
from pathlib import Path

from . import build


def main():
    parser = argparse.ArgumentParser(prog="python -B -m genedock.builder",
                                     description="Build and verify the reference graph offline.")
    parser.add_argument("source", metavar="SOURCE_DIR", type=Path)
    parser.add_argument("destination", metavar="NEW_DB", type=Path)
    args = parser.parse_args()
    try:
        print(build(args.source, args.destination))
    except (ValueError, OSError, sqlite3.Error, FloatingPointError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
