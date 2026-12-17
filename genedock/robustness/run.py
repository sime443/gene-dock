"""Reproduce all eight analyses from the same pinned inputs as V3.4."""

from concurrent.futures import ThreadPoolExecutor
from threadpoolctl import threadpool_limits

from .. import check
from ..adaptive.results import verify as verify_previous
from ..adaptive.run import read_studies
from ..cohort import graph
from ..diagnostics.folds import prepare_selected
from ..series.analysis import operators
from . import CODES
from .analysis import evaluate, external


def compute(tcga, cptac, jobs=1):
    check(type(jobs) is int and 1 <= jobs <= 4, "Use one to four workers")
    verify_previous()
    selections, targets = read_studies(tcga, cptac)
    with threadpool_limits(limits=1), ThreadPoolExecutor(max_workers=jobs) as pool:
        g = graph()
        evs = {k: prepare_selected(k, selections, g) for k in CODES}
        del selections
        ops = operators(g)

        def evaluate_source(code):
            print("Checking", code, flush=True)
            return evaluate(evs[code], ops)

        keys = CODES[:-1]
        runs = dict(zip(keys, pool.map(evaluate_source, keys), strict=True))
        data = {code: r[0] for code, r in runs.items()}
        data["COAD_READ"], _ = evaluate(evs["COAD_READ"], ops, transfer=runs["COAD"][1])
        for code in ("LUAD", "PAAD"):
            data["CPTAC_" + code] = external(code, evs[code].study.c, targets[code].cohort(g),
                                             g, ops, runs[code][1])
    return data
