"""Rebuild V3.3 directly from the study snapshots and the pinned graph."""

from concurrent.futures import ThreadPoolExecutor

from threadpoolctl import threadpool_limits

from .. import check, load
from ..cohort import graph
from ..diagnostics.folds import prepare_selected
from ..diagnostics.results import verify as verify_previous
from ..series import PROJECTS
from ..series.analysis import operators
from ..series.results import OUT as SERIES
from ..series.selection import read_selection
from . import CODES, DRAWS, design
from .analysis import evaluate
from .controls import blocks, fixed, trial
from .external_inputs import read_external
from .preflight import separate_roots
from .sensitivity import repeat
from .transport import external


def read_studies(tcga, cptac):
    """Verify both snapshots and check distinct TCGA cases before any fit."""
    separate_roots(tcga, cptac)
    targets = read_external(cptac)
    previous = load(SERIES / "summary.json")
    selections, seen = {}, set()
    for code in PROJECTS:
        study = read_selection(tcga, code)
        check(seen.isdisjoint(study.people), "Participant overlap across TCGA projects.")
        check(len(study.people) == previous[code]["flow"]["eligible"], "TCGA cohort size changed.")
        seen.update(study.people)
        selections[code] = study
    return selections, targets


def run(tcga, cptac, jobs=1):
    design()
    verify_previous()
    check(type(jobs) is int and 1 <= jobs <= 4, "Use one to four workers")
    selections, targets = read_studies(tcga, cptac)
    extra = {}
    with threadpool_limits(limits=1), ThreadPoolExecutor(max_workers=jobs) as pool:
        g = graph()
        evs = {key: prepare_selected(key, selections, g) for key in CODES}
        del selections
        ops = operators(g)

        def evaluate_source(key):
            print("Evaluating", key, flush=True)
            return evaluate(key, evs[key], ops)

        def control(i):
            print("Network control", i, flush=True)
            return trial(g, evs, cache, i)

        sources = [key for key in CODES if key != "COAD_READ"]
        fitted = dict(zip(sources, pool.map(evaluate_source, sources), strict=True))
        studies = {k: result for k, (result, _) in fitted.items()}
        studies["COAD_READ"], _ = evaluate("COAD_READ", evs["COAD_READ"], ops,
                                           transfer=fitted["COAD"][1])
        for key in ("LUAD", "PAAD"):
            print("External test", key, flush=True)
            extra[key] = external(key, evs[key].study.c, targets[key], g, ops, fitted[key][1])
        sensitivity = repeat(evs, targets, g, ops)
        cache = {key: blocks(ev) for key, ev in evs.items()}
        observed = {key: fixed(ev, cache[key], ops) for key, ev in evs.items()}
        del ops
        controls = list(pool.map(control, range(1, DRAWS + 1)))
    return dict(studies=studies, external=extra, observed=observed, controls=controls), sensitivity
