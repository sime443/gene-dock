"""Cheap directory checks shared by the CLI and the numerical runner."""

from itertools import combinations
from pathlib import Path

from .. import check


def separate_roots(*folders):
    """Reject nested or identical inputs and destinations before loading models."""
    paths = [Path(folder) for folder in folders]
    for path in paths:
        check(not any(p.is_symlink() for p in (path, *path.absolute().parents)),
              "Use directories without symbolic links.")
        check(all(not p.exists() or p.is_dir() for p in path.absolute().parents),
              "Expected directory parents.")
    for a, b in combinations((p.resolve() for p in paths), 2):
        check(not a.is_relative_to(b) and not b.is_relative_to(a),
              "Keep the input and output directories separate. None may contain another.")
