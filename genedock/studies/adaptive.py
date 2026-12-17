"""Opt-in, within-study V3.3 model selection on a sealed local cohort.

Use the published fitting and selection functions. No published scores or
participant counts enter this calculation. Return aggregate diagnostics to the
caller, which keeps precise counts and selection details in the private output.
"""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from .. import check
from ..adaptive import ARMS, COMPARISONS as ORIGINAL, POLICIES
from ..adaptive.analysis import attach, outer
from ..adaptive.results import (graph_pairs, selection_status, validate_choices,
                                validate_scores, validate_support)
from ..adaptive.selection import nested
from ..benchmark import independent_points
from ..diagnostics.analysis import _round
from ..diagnostics.folds import Evaluation
from ..diagnostics.stability import changes
from ..series.analysis import operators
from .analysis import prepare
from .inference import site_interval
from .catalog import CODES
from .inputs import read_inputs, seal
from .synthetic import fixture
from .workspace import write_new


# Additional comparisons are evaluated after selection. Neither menu changes.
COMPARISONS = {
    **ORIGINAL,
    "adaptive_genes": ("adaptive", "genes"),
    "gene_physical_genes": ("gene_physical", "genes"),
    "gene_physical_base": ("gene_physical", "anchor"),
    "graph_path": ("graph", "path"),
}


def _aggregate(ev, ops):
    mixed, fixed, reach = outer(ev, ops)
    check(np.array_equal(mixed, ev.study.mixed[10]), "Study eligibility changed")
    scores, selected, support, people = attach(ev, fixed, mixed, nested(ev.study, ops))
    models = {}
    for name in (*ARMS, *POLICIES):
        pts, total = independent_points(ev.y[mixed], ev.sites[mixed], scores[name][mixed])
        check(total == support["pairs"] and total > 0, "Mismatched evaluation pairs")
        models[name] = dict(points=pts, auc=pts / total)
    differences = changes(ev.y, ev.sites, mixed, scores, COMPARISONS, interval=site_interval)
    values = reach[people]
    check(np.isfinite(values).all() and (values[:, 1] <= values[:, 0] + 1e-8).all(),
          "Unexpected effective neighbour counts")
    effective = dict(zip(("graph", "squared"), np.median(values, axis=0), strict=True))
    return _round(dict(models=models, differences=differences, support=support,
                       choices=selected, effective=effective))


def evaluate(study, code, *, mode="research"):
    """Evaluate all candidates and both site-separated policies on identical pairs."""
    check(type(code) is str and code in CODES, "Unknown project")
    check(type(mode) is str and mode in ("research", "synthetic"), "Unknown study mode")
    ev = Evaluation(study, tuple(study.sites), np.ones(len(study.y), bool), study.y, study.s)
    with threadpool_limits(limits=1):
        result = _aggregate(ev, operators(study.g))
    support = result["support"]
    validate_support(support)
    validate_scores(result, support["pairs"], external=False, comparisons=COMPARISONS)
    validate_choices(result["choices"], support, result["models"])
    primary = result["differences"]["primary"]
    check(primary["gained"] + primary["lost"] <= graph_pairs(result),
          "More ranking changes than network pairs")
    return dict(schema=1, project=code, mode=mode, status=selection_status(support), **result)


def demo_study(code):
    """Exercise the local workflow on 160 fictitious profiles in eight sites.

    The original five-site demonstration leaves only 96 training people after
    two exclusions. Eight groups of 20 retain 120 and exercise nested selection.
    Assign sites by row order only, before sealing, independently of outcomes.
    """
    network, tables = fixture(code)
    header, *roster = tables["participants.csv"].splitlines()
    rows = []
    for index, row in enumerate(roster):
        person, project, _, label = row.split(",")
        rows.append(f"{person},{project},S{1 + index // 20:03d},{label}")
    tables["participants.csv"] = "\n".join([header, *rows]) + "\n"
    with TemporaryDirectory() as tmp:
        folder = Path(tmp).resolve() / "demo"
        write_new(folder, tables)
        seal(folder, code)
        people, hits = read_inputs(folder, code)
    return prepare(people, hits, network)


def demo(code):
    return evaluate(demo_study(code), code, mode="synthetic")
