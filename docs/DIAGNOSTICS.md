# Where does ranking performance change?

[Open the V3.2 report](../diagnostics/results/index.html) in a browser after extraction. All the results come from a post hoc analysis of the same 2,094 eligible cases, including the 149 rectal cases counted once. V3.1 results were known before the [main diagnostic design](../diagnostics/design.json). A [separate influence check](../diagnostics/sensitivity.json) followed inspection of the distribution of hit counts. There was no prospective registration or new population.

## The key comparison

The earlier direct and graph models differ in more than one respect. The direct model averages exact-gene and pathway similarity. If two rare profiles both lack pathway annotations it uses their exact-gene similarity in place of the empty pathway term. The graph model instead propagates the rare profiles on two networks and compares their pathway projections. Changing models changes exact-gene weighting, handling of empty projections and network use together.

V3.2 adds a comparison using the same pathway features with and without network propagation. Both models retain the same baseline of common features and counts. Each has its own fitted coefficients. The primary estimate subtracts the unpropagated pathway model's within-site AUROC from the graph model's. It includes changes in pathway coverage and cosine normalisation. It cannot tell whether specific network connections have biological relevance.

| Analysis | Possible points | Baseline | Rare pathways added | Propagated | Change from propagation | Equal-site change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LUAD | 3,379 | 1,744 | 1,739 | 1,770 | +0.00917 | +0.00560 |
| COAD | 6,606 | 3,855 | 3,908 | 3,914 | +0.00091 | +0.01269 |
| PRAD | 3,295 | 2,385 | 2,380 | 2,388 | +0.00243 | +0.01781 |
| OV | 2,308 | 1,281 | 1,184 | 1,157 | −0.01170 | +0.05773 |
| PAAD | 320 | 178 | 157 | 158 | +0.00313 | −0.07037 |
| COAD → READ | 1,206 | 742 | 712 | 688 | −0.01990 | −0.01725 |

A correctly ordered opposite-label pair from the same site earns one point, with half credit for a tie within 1e-12. People can appear in more than one pair. Dividing points by possible points gives the pair-weighted AUROC. The equal-site analysis first computes differences at each informative site and then averages them. Compare models within a row. The endpoints differ, and the rows do not form a pooled trial.

## Interpreting the losses

- **Pancreatic cancer.** The loss already appears when adding pathway features. Against the original direct model the change is −12 ranking points. Removing the empty-profile fallback costs one, replacing the remaining exact-gene component costs 12 and propagation recovers one. That recovery reverses with equal site weighting. Only 7 of 23 site deletions retained enough training support. Evidence for a benefit is weak.
- **Ovarian cancer.** Adding pathway features costs 97 points, and the graph loses 27 more. Equal site weighting reverses the second step. Both the pathway and graph models trail the baseline under both weighting schemes. The additional loss from propagation alone is therefore sensitive to the mix of sites.
- **Transfer to rectal cancer.** The pathway model loses 30 points relative to the baseline. Propagation costs another 24, with 28 points gained and 52 lost. This remains a loss under equal weights and every single-site scoring omission. One site supplied 81.6% of pairs. The test shifts anatomy within TCGA, with disjoint cases and tissue source sites. There is no independent external clinical validation.
- **Lung, colon and prostate cancer.** The primary changes are positive and small. In colon cancer most of the gain occurs before propagation. In lung and prostate the isolated physical layer scored higher than the combined graph. These are leads for testing on independent data. The four complete refit intervals all include zero.

## How to read the controls

The [original study guide](SERIES.md) gives the exact endpoints, inclusion rules, site splits and aggregate counts. All 24 input files, the graph and the training rules are unchanged. No new cases are included. The standalone READ comparison remains unsupported because its minimum training size is 82. The transfer calculation trains only on COAD and uses READ solely for evaluation. The software checks all four original point totals, pair counts, support and selected site summaries against the frozen results before releasing any new report.

Each training fold defines rare genes at strictly below 1% of eligible training people, including people with zero mapped features in that denominator. The fit uses mapped profiles. Evaluation requires both common and rare mapped hits and opposite labels at a site. All fits keep a free intercept and ridge penalty 10. The same pairs are used for every variant within an analysis.

### Representations

| Arm | Change relative to the common baseline |
| --- | --- |
| anchor | Common gene and pathway similarities plus standardised log hit counts |
| direct | Add the average of exact rare genes and native pathways with the original fallback |
| raw_blend | As direct with the empty-profile fallback disabled |
| genes, path | Add only exact rare genes or only their unpropagated pathway projection |
| physical, dependency | Add rare pathway similarity after propagation on the indicated network |
| graph | Add the average of the two propagated similarities, with restart probability 0.30 |
| hybrid | Add an equal mixture of exact rare genes and the graph component |
| diagonal, path_diag, graph_diag | Retain only the diagonal of the direct, pathway or graph addition respectively |
| quarter, half | Multiply the graph addition by 0.25 or 0.50 before refitting |

The differences from direct to raw_blend to path to graph add up exactly in ranking points. The alternative order goes from raw_blend through hybrid to graph. Order can change how the total is allocated. Each diagonal control isolates the effect of changing training self-similarity without adding similarity between different people. The penalty is held fixed, so changing a kernel weight also changes relative regularisation.

### Fitting, novelty and influence

Fit the graph model once. The **fit_only** score retains the model's fitted intercept and shared baseline contribution, omitting the extra graph contribution at scoring. **Seen** retains the graph contribution for rare hits seen in training and recomputes the held-out cosine after removing training-unseen hits. Restoring the full vector gives **graph**. The training matrix is checked for equality. Counts stay fixed. The differences from anchor to fit_only to seen to graph partition the total change in ranking points. Their magnitudes describe this particular calculation order.

The **trim** variants remove the single training profile with the largest mapped hit count from the ridge solve. Ties go to the first sorted case. Transformations, thresholds, count scaling and evaluation pairs stay fixed. Even after removal the graph still trails its corresponding baseline in OV, PAAD and transfer. This coefficient sensitivity check does not refit the whole preprocessing pipeline or justify dropping anyone from future studies.

The **shuffle** control reassigns the held-out graph contribution within paired people in the same collection site and rare-hit count band (1–4, 5–9, 10–19, 20–49, 50 or more). Each recipient retains their shared score. The code generates 999 seeded draws per analysis and reports differences relative to fit_only. Movable counts people in blocks of size two or more. Mean moved is the average number moved per draw. At least counts draws matching or exceeding the observed difference. The bands are approximate and shuffling can break association with the shared score. This descriptive control is neither a formal significance test nor an edge randomisation experiment.

### Uncertainty and coverage

Primary refit intervals remove each mapped site, rebuild training-dependent classifications and mixed eligibility, and refit all remaining site-out folds. The two orders of a held-out site pair share one training solution. The approximate 95% jackknife interval uses the site-based standard error and a t multiplier with one fewer degree of freedom than mapped sites. All deletions must pass the V3.1 support checks. Reported refit limits show the extremes of the individual deletion estimates. No transfer refit interval is reported.

Fixed intervals resample informative sites 10,000 times with the original predictions. Omission ranges delete each informative site from scoring alone. Concentrated sites can make all of these estimates unstable. The 27 contrasts per analysis are exploratory and have no multiple-testing adjustment. No model is selected or promoted here.

Coverage columns average over distinct paired people, giving each one vote. Rare is their mean number of mapped rare hits. Novelty is the mean fraction absent from training. Exact any indicates at least one exact overlap with training. Other any columns check nonempty native, physical or dependency projections. Contact averages the fraction of mapped training people whose rare cosine exceeds 1e-12. Even negligible similarities count. Diagonal changed flags a difference above 1e-10 between graph and direct self-similarity. Top share averages the largest training profile's share of mapped training hits across paired test people.

## Reproduce the checks

From a clean checkout using CPython 3.12, the following commands use only the standard library. The output directory must be new and outside the repository.

```sh
python -B -m genedock verify --strict
python -B -m genedock.diagnostics verify
python -B -m genedock.diagnostics tables ../diagnostic-tables
```

For numerical reproduction, install the [pinned dependencies](../requirements.txt), follow the [graph guide](GRAPH.md) and use the 24 [pinned series inputs](../series/inputs.json) under their [provider terms](../NOTICE.md). If needed, the optional download command from [V3.1](SERIES.md) is `python -B -m genedock.series fetch ../series-input`. The following run is offline and can take several minutes and several GB of memory.

```sh
python -B -m genedock.diagnostics run ../series-input ../diagnostic-refit
```

The command checks all recomputed aggregates against the release before writing any output. The report, JSON file and five CSVs contain aggregate results only. The [score table](../diagnostics/results/models.csv) and [paired comparisons](../diagnostics/results/differences.csv) show the primary and secondary checks. [Refits](../diagnostics/results/refits.csv), [coverage](../diagnostics/results/coverage.csv) and [reassignment results](../diagnostics/results/shuffle.csv) provide sensitivity measures. Numeric output is rounded to seven decimal places after scoring. Empty refit fields mean unsupported or inapplicable, never zero.
