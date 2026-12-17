"""Inspect local requirements without fitting, downloading data or echoing paths."""
from importlib import metadata
import os
from pathlib import Path
import sqlite3
import sys

from . import ROOT, sha
from .reference_files import SOURCES


def inspect(reference=None):
    messages = ["Read-only setup report. No study or outcome data inspected.",
                "Offline reports are available via START.html without Python."]
    if sys.version_info[:2] != (3, 12) or sys.implementation.name != "cpython":
        messages.append("Use CPython 3.12 to match the tested numerical environment.")
    changed = []
    for spec in (ROOT / "requirements.txt").read_text(encoding="utf-8").splitlines():
        if not spec or spec.startswith("#"):
            continue
        name, expected = spec.split("==")
        try:
            if metadata.version(name) != expected:
                changed.append(spec)
        except metadata.PackageNotFoundError:
            changed.append(spec)
    if changed:
        messages.append("Missing or different packages. Check " + ", ".join(changed) + ".")
        messages.append("Install with python -m pip install -r requirements.txt in the study environment.")
    else:
        messages.append("Package versions match. Fictional demos need no external graph.")
    variables = ("GENE_DOCK_GRAPH", "GENE_DOCK_GRAPH_SHA256")
    missing = [k for k in variables if not os.environ.get(k)]
    if missing:
        messages.append("Graph unchecked. Set " + " and ".join(missing) + " as described in docs/GRAPH.md.")
    elif not hasattr(sqlite3.Connection, "deserialize"):
        messages.append("Graph unavailable. Install Python with SQLite deserialization support.")
    else:
        try:
            from .cohort import graph
            graph()
        except (OSError, ValueError, RuntimeError, ImportError, AttributeError, sqlite3.Error):
            messages.append("Graph verification failed. Check packages, the absolute snapshot path, "
                            "trusted digest and graph content using docs/GRAPH.md.")
        else:
            messages.append("Graph file and reference content verified. Use studies check with "
                            "--with-graph to test a sealed exploratory cohort.")
    if reference is not None:
        folder = Path(reference).absolute()
        for name, digest in SOURCES.values():
            status = "missing, linked or unreadable"
            try:
                path = folder / name
                if (not any(p.is_symlink() for p in (path, *path.parents))
                        and not folder.resolve().is_relative_to(ROOT) and path.is_file()):
                    status = "verified" if sha(path) == digest else "digest mismatch"
            except (OSError, RuntimeError):
                pass
            messages.append(name + " · " + status)
    messages.append("This is a diagnostic inventory. A run verifies its own inputs again.")
    return messages
