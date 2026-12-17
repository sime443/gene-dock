"""Within-project binary ranking using the shared fold engine."""

import numpy as np
from threadpoolctl import threadpool_limits

from .. import ARMS, CONTRASTS, check
from ..benchmark import augmented, independent_points
from ..cohort import _mixed
from ..engine import Study, frequency, ridge
from ..metrics import panel, pairs
from .inference import site_interval
from .inputs import assemble


class ProjectStudy(Study):
    """Bind a local cohort to the same models with no breast-specific controls."""

    def __init__(self, cohort, network):
        keep = cohort.burden > 0
        check(keep.any(), "No mapped features. Check the reference and gene identifiers.")
        groups = {10: np.where(_mixed(cohort.x, cohort.site, 10)[keep], "mixed", "other")}
        self._bind(network, cohort, keep, groups)
        self._check_folds()

    def _check_folds(self):
        check(len(self.sites) >= 3, "Fewer than three sites have mapped profiles.")
        for site in self.sites:
            tr = self.s != site
            check(set(self.y[tr]) == {0, 1}, "A training fold lacks one outcome class.")
            common, absent = frequency(self.c.x, self.c.site, [site], 10)
            check(common.any(), "A training fold has no common features.")
            # With 100 or fewer eligible training participants even one hit
            # reaches the common threshold. Such a fold cannot test the addition.
            check((~common & ~absent).any(),
                  "A training fold lacks observed rare features under the 1% rule.")
        mask = self.mixed[10]
        check(mask.any(), "No profiles meet both frequency criteria.")
        a, b, site_codes = pairs(self.y, self.s, mask)
        check(len(np.unique(site_codes)) >= 3,
              "Need at least three sites with eligible opposite-class pairs.")
        check(min(len(np.unique(a)), len(np.unique(b))) >= 10, "Insufficient paired support.")


def prepare(people, hits, network):
    """Check fold support before allocating the numerical caches."""
    return ProjectStudy(assemble(people, hits, network), network)


def _predict(study):
    scores = {arm: np.full(len(study.s), np.nan) for arm in ARMS}
    for held in study.sites:
        fold = study.fold([held], verify=True)
        test = ~fold.train
        for arm in ARMS:
            matrix = fold.kernels[arm]
            value = ridge(matrix, study.y, fold.train)
            alternate = augmented(matrix, study.y, fold.train)
            check(np.allclose(value, alternate, atol=1e-10, rtol=0), "Solver check failed.")
            flipped = study.y.copy()
            flipped[test] = 1 - flipped[test]
            check(np.array_equal(value, ridge(matrix, flipped, fold.train)),
                  "Held-out outcome affected predictions.")
            scores[arm][test] = value
    check(all(np.isfinite(p).all() for p in scores.values()), "Incomplete held-out scores.")
    return scores


def evaluate(study, code, *, mode):
    """Fit the four models locally. Only the aggregate projection can leave this function."""
    with threadpool_limits(limits=1):
        scores = _predict(study.prepare())
        y, site, ix = study.y, study.s, study.mixed[10]
        sample, models, results, counts = panel(y, site, ix, scores)
        for arm, values in scores.items():
            correct, total = independent_points(y[ix], site[ix], values[ix])
            check(total == sample["pairs"] and correct == models[arm]["points"],
                  "Paired ranking check failed.")

    def rounded(v):
        return round(float(v), 3) or 0.0

    comparisons = {}
    for name, (left, right) in CONTRASTS.items():
        net = results[left][1] - results[right][1]
        comparisons[name] = {"delta": rounded(net.sum() / sample["pairs"]),
                             "fixed_95": [rounded(x) for x in site_interval(counts, net)]}
    return {
        "schema": 1, "mode": mode, "project": code,
        "models": {arm: rounded(models[arm]["auc"]) for arm in ARMS},
        "comparisons": comparisons,
    }
