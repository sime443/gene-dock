"""Rebuild the descriptive analyses with the verified V3.5 folds and selection code."""

from concurrent.futures import ThreadPoolExecutor

from threadpoolctl import threadpool_limits

from .. import check
from ..adaptive.run import read_studies
from ..cohort import graph
from ..diagnostics.folds import prepare_selected
from ..robustness import CODES
from ..robustness.results import verify as previous
from ..series.analysis import operators
from .analysis import Population, internal, transfer
from .clinical import read_profiles


def compute(tcga, cptac, jobs=1, *, intake=None):
    check(type(jobs) is int and 1 <= jobs <= 4, "Choose one to four workers")
    previous()
    selections, targets = read_studies(tcga, cptac)
    clinical = read_profiles(tcga, cptac, selections, targets)
    if intake is not None:
        from .intake import audit
        intake.update(audit(clinical))
    with threadpool_limits(limits=1), ThreadPoolExecutor(max_workers=jobs) as pool:
        g = graph()
        ops = operators(g)
        codes = CODES[:-1]
        ev = {k: prepare_selected(k, selections, g) for k in codes}
        populations = {k:Population(e.study.c,clinical[k]) for k,e in ev.items()}

        def analyse(code):
            print("Comparing sites", code, flush=True)
            return internal(ev[code], ops, populations[code])

        tests = dict(zip(codes, pool.map(analyse,codes), strict=True))
        data = {k:r[0] for k,r in tests.items()}
        prepare_selected("COAD_READ", selections, g)  # verify disjoint cases and sites
        rectum = Population(selections["READ"].cohort(g), clinical["READ"])
        data["COAD_READ"] = transfer(populations["COAD"], rectum, g, ops, tests["COAD"][1],
                                     pooled=False)
        for key in ("LUAD","PAAD"):
            name = "CPTAC_" + key
            target = Population(targets[key].cohort(g), clinical[name])
            data[name] = transfer(populations[key], target, g, ops, tests[key][1], pooled=True)
    return data
