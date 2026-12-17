# Gene Dock V3.4 | Reproduce the V3.3 adaptive comparison

The commands below reproduce the published studies. Use the [opt-in local route](STUDIES.md) to analyse a separate study. The [fixed prostate transfer](VALIDATION.md) has its own protocol. The numerical aggregates here are unchanged. V3.4 pairs each chart with its own interpretation and table, checks independence of recorded TCGA case IDs across the six inputs, and validates both source folders before fitting.

[Open the report](../adaptive/results/index.html) locally. The [analysis design](../adaptive/design.json) and [external plan](../adaptive/external.json) describe the comparisons. The V3.1 and V3.2 results informed this exploratory analysis. File digests identify content and do not establish preregistration.

## Read the results

The primary question is whether offering network features changes ranking compared with offering the same options without propagation. Both selectors can decline to add any rare-gene similarity. A positive change favours the wider menu. A correctly ordered positive–negative pair earns one point, a tie half a point. AUROC is the fraction of possible points earned.

| Test | Network choices by pair | Reference AUROC | Adaptive AUROC | Net points | AUROC change |
| --- | ---: | ---: | ---: | ---: | ---: |
| Lung | 0 / 3,379 | 0.5220 | 0.5220 | 0 | 0.00000 |
| Colon | 480 / 6,606 | 0.5825 | 0.5814 | −7 | −0.00106 |
| Prostate | 779 / 3,295 | 0.7284 | 0.7326 | +14 | +0.00425 |
| Ovary | 1,754 / 2,308 | 0.5412 | 0.5095 | −73 | −0.03163 |
| Pancreas | 0 / 320 | Fallback | Fallback | — | — |
| Colon → rectum | 1,206 / 1,206 | 0.6053 | 0.5871 | −22 | −0.01824 |

The first column counts evaluation pairs on which the wider selector used a network. Decisions are made once per test split. A large site can dominate the count. The difference changes sign for colon with equal site weighting. Prostate gained 24 and lost 10 points. Its fixed-score interval runs from zero to +0.01313. This modest exploratory result leaves the existing default unchanged.

## Reproduce the release

From the checkout root in CPython 3.12, the following commands need only the standard library. Use a clean checkout and a fresh destination outside it. The second command rebuilds all ten adaptive outputs from two checked aggregate files.

```sh
python -B -m genedock verify --strict
python -B -m genedock.adaptive tables ../adaptive-tables
```

For numerical reproduction install the [dependencies](../README.md#install-dependencies-and-run-tests), set the two environment variables in the [reference graph guide](GRAPH.md) and review the [data credits](../NOTICE.md). A matching graph is required. Raw study files and the graph are excluded. The two optional fetch commands contact UCSC Xena for the exact public objects listed in the [TCGA](../series/inputs.json) and [CPTAC-3](../adaptive/inputs.json) catalogues. Existing verified inputs can be reused by skipping the relevant fetch. Each folder must hold just the designated study files. The rerun itself operates offline.

```sh
python -B -m genedock.series fetch ../tcga-series
python -B -m genedock.adaptive fetch ../cptac-study
python -B -m genedock.adaptive run ../tcga-series ../cptac-study ../adaptive-rerun
```

The default is one worker. For more memory-intensive parallel execution append `--jobs 2`, `--jobs 3` or `--jobs 4`. Numerical library threads are limited to one per operation. The command verifies all fixed-study and control totals and compares both recomputed objects with the reference before writing. Changed inputs, model scores or eligibility counts stop reproduction. Use a separate analysis entry point if deliberately changing the design. Keep local raw inputs, identifiers, predictions and graph derivatives out of commits.

## Selection on training sites

The [series methods](SERIES.md) define cases, pathology categories and matching. There are 2,094 distinct eligible cases across six TCGA projects, including the rectal cases once. Of these, 1,929 contribute pairs. The original breast study is separate. We never pool scores from different diseases.

1. Hold out one complete tissue source site. Within the training set leave out each remaining site in turn. Exclude both sites when calculating the 1% frequency cut, count scaling and ridge fits. A pair of omitted sites can share the same fitted model. Only the inner validation site's scores and labels enter that decision.
2. Use mixed profiles with both common and rare mapped hits. Count pairs only within the same informative site. Training splits need both outcomes and observed common and rare features. The selection step needs at least three informative validation sites and ten distinct paired people per class. If support fails, both policies use the baseline.
3. Allow a new recipe only when it strictly beats the baseline on both pair-weighted and equal-site inner AUROC. Maximise their arithmetic mean. Use the declared order for exact ties. Refit on the full outer training split, then score the held-out site. The candidate list is discrete. No continuously optimised weights or individualised treatment scores are produced.
4. For transfer to rectal cancer, choose once using the full colon site-out results. Refit on colon alone. Mask rectal labels during fitting and use the actual rectal sites only when comparing scores. The chosen reference used exact genes. The wider selector chose genes plus the physical layer.

Seven of 23 pancreatic decisions had sufficient internal training support. Those sites contributed no positive–negative pairs. The machine-readable scores retain the common baseline fallback on all 320 pairs, flagged as `fallback_only`. The resulting zero difference carries no information about selection. Using the full pancreatic source for the external test requires one fewer level of site exclusion and did meet the selection rule.

## Four checks on underperformance

**Candidate weights.** Every recipe uses the V3.2 common-gene and count baseline with ridge penalty 10. Four options use no network propagation. The larger menu adds the fixed graph at full or quarter weight, either network layer alone, an equal blend of exact genes with each of these three full-weight graph variants, and the sharpened graph with and without exact genes. The [design](../adaptive/design.json) gives the exact formula for each. The graph averages physical and dependency propagated pathway similarities. Changing kernel weights also changes relative regularisation.

**Dilution.** For each paired test profile we measured the effective number of training neighbours as the squared sum of the nonnegative similarities divided by their sum of squares. A zero vector counts as zero. The median summarises profiles, without weighting by pair count. Squaring each entry reduces the influence of weak matches. This manipulation cannot establish that dilution caused the original loss.

**Diagonal sensitivity.** The original square changes a self-similarity of 0.5 to 0.25 when only one layer has a nonempty projection. After scoring we corrected the design description and repeated the fixed comparison with the original diagonal restored. This extra model was excluded from both menus. Restoring the diagonal changed at most two points in each study. The row count in the sensitivity table counts affected training appearances across fits, so a person can contribute repeatedly.

**Retaining identities and network controls.** Compare the 50/50 gene–graph blend against both parents. Separately, for each of 19 draws, permute gene labels within exact unweighted degree in each layer, independently across layers. Leave isolated nodes in place. Remap both endpoints together while keeping the original edge weights, pathway memberships and gene records. Each layer retains its topology and degrees. Weighted degrees and alignment across layers may change. Recompute both walks and refit the fixed graph in every evaluation split. Draw zero is the real graph. A single draw is shared across studies. These controls test network assignments for the fixed model only. Nineteen draws give coarse descriptive counts.

## External test in a separate programme

We reviewed cohort availability and class counts before prediction. We used the public Xena GDC release 40.0 CPTAC-3 clinical and whole-exome tables and their metadata. See the [NCI programme](https://gdc.cancer.gov/about-gdc/contributed-genomic-data-cancer-research/clinical-proteomic-tumor-analysis-consortium-cptac) and [study description](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001287.v11.p5). Require primary tumour and primary descriptor, pathologically confirmed diagnosis and primary disease. Use the TCGA pathological N mapping. Select bronchus and lung with morphology 8140/3 or pancreas with 8500/3. The lung definition is narrower than in the TCGA series.

Join on the complete sample key. Require a mutation record with a nonempty tumour barcode, gene and effect. Choose the first eligible barcode and sample in lexical order before filtering coding consequences. This can underrepresent cases without reported calls. The case-level prior-treatment exclusion could not be matched. A separate study programme is useful evidence about transfer, although we did not link people across programmes to prove non-overlap.

Choose on the corresponding TCGA project alone. Fit on that source, including zero-mapped cases in training frequency denominators. Mask all target labels for prediction. After scoring, use eligible target labels to evaluate profiles with both common and rare mapped hits. With no usable collection-site codes, we compare every positive–negative pair within each target disease. At least ten distinct people in each class are required.

| Target | Eligible | Mapped | Scored (+ / −) | Both chose | Selected | Graph − baseline, 95% interval |
| --- | ---: | ---: | ---: | --- | ---: | --- |
| Lung | 219 | 218 | 217 (78 / 139) | Baseline | 0.58393 | −0.00609 [−0.04768, +0.03597] |
| Pancreas | 153 | 153 | 150 (118 / 32) | Exact genes | 0.54661 | +0.04423 [−0.00344, +0.09481] |

Neither selected a network. The target results for fixed alternatives are exploratory. Do not select the best target result and call that a validated choice. These pooled scores are not directly comparable with the TCGA within-site estimates.

## Uncertainty and data files

We resampled informative TCGA sites or, for the external targets, people separately within each class. Each comparison uses the same resampling weights on both sides over 10,000 draws. Intervals are empirical 2.5th and 97.5th percentiles conditional on fitted predictions. They omit training and selection uncertainty. The external intervals also omit site clustering. The omission ranges remove one scoring site at a time with fixed predictions. Comparisons are exploratory with no multiplicity correction. Sample composition, endpoint definitions and study overlap remain limitations. No causal or clinical conclusions follow.

- [Scores](../adaptive/results/scores.csv) and [comparisons](../adaptive/results/comparisons.csv) include 13 fixed recipes, both policies and 15 contrasts per evaluation. Positive changes favour the first model. Blank site fields mean site data were unavailable.
- [Choices](../adaptive/results/choices.csv), [support](../adaptive/results/coverage.csv) and [external flow](../adaptive/results/external.csv) distinguish decisions, sites, people and pairs.
- [Controls](../adaptive/results/networks.csv) record every draw. [Diagonal check](../adaptive/results/sensitivity.csv) records fixed-model point totals.
- [Main aggregates](../adaptive/results/summary.json) and [sensitivity aggregates](../adaptive/results/sensitivity.json) supply the report. Machine-readable AUROCs and differences are rounded separately to seven decimal places.
