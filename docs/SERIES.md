# Five cancer groups in Gene Dock 3.1

[Open the offline report](../series/results/index.html) after extracting the source. The [selection table](../series/results/flow.csv), [model totals](../series/results/models.csv), [comparisons](../series/results/comparisons.csv) and [summary](../series/results/summary.json) contain aggregate results. Each analysis is separate from the original [breast benchmark](METHODS.md).

## Research question and scope

Does the identity of genes with rare somatic alterations help rank a recorded pathology category once the common changes and the number of common, rare and unresolved hits are known?

This exploratory retrospective study uses six TCGA projects. The analysis plan followed inspection of field availability, class counts and site sizes. The [fixed design](../series/design.json) specifies the outcomes, selection rules and comparisons used for fitting. Its digest checks the file contents. There was no public prospective registration. All results remain research findings. No survival, future disease risk, causation or treatment effect was estimated.

## What was compared

| Project | Positive group | Negative group | Additional restriction |
| --- | --- | --- | --- |
| LUAD, lung adenocarcinoma | Pathological N1–3 | N0 | None |
| COAD, colon adenocarcinoma | Pathological N1–3 | N0 | None |
| READ, rectal adenocarcinoma | Pathological N1–3 | N0 | Separate cohort |
| PRAD, prostate adenocarcinoma | Gleason pattern sum 8–10 | Sum 4–7 | Both recorded patterns required |
| OV, ovarian serous carcinoma | FIGO IV | FIGO I–III | Morphology 8441/3, 8460/3 or 8461/3 |
| PAAD, pancreatic cancer | Pathological N1–3 | N0 | Morphology 8500/3 only |

For N categories the positive set is exactly N1, N1a, N1b, N1c, N2, N2a, N2b and N3. N1c may include tumour deposits without a positive lymph node, so the outcome concerns the recorded N category. See the [NCI colon cancer staging discussion](https://www.cancer.gov/types/colorectal/hp/colon-treatment-pdq). Retain the original staging labels without restaging or harmonising editions. The prostate definition sums the recorded primary and secondary Gleason patterns, each between 2 and 5 in these files. It ignores tertiary patterns. Exact stage strings, columns and accepted values are in the design. Unlisted and missing outcomes are excluded, including NX. These are analytic choices. They do not define clinical thresholds for care.

## Selection and provenance

The [catalogue](../series/inputs.json) pins the two compressed tables and two metadata files for each project. The somatic calls come from the UCSC Xena GDC release 40.0 whole-exome files on hg38. Clinical tables use release 41.0. The two releases need not cover the same cases. Both file identity and the matching step matter. See [attribution](../NOTICE.md) and the [GDC barcode documentation](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/).

1. Count people with a primary tumour sample of [type 01](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes) in the expected project. Require the case identifier to match the first 12 characters of the sample identifier. Use the two-character tissue source site (TSS) field as the split unit. A TSS is a collection code and may not correspond one-to-one to a treating hospital.
2. Require prior treatment recorded as “No” and apply the morphology restrictions above. The timing field cannot exclude undocumented treatment. Keep only eligible samples with a known outcome. Conflicting binary labels for the same person stop the analysis.
3. Join by the full 16-character sample code. Require a somatic record with a matching 28-character tumour aliquot barcode. Exclude blank placeholder rows. For each person choose the first eligible aliquot in lexical order before consequence filtering. This defines a mutation-record cohort. It may underrepresent people without reported calls. The data do not provide a complete roster of successfully sequenced, mutation-free samples.
4. Deduplicate gene symbols for the selected aliquot using the original [coding consequence set](../genedock/cohort.py). Use the verified graph, symbol mapping and pathway definitions. Keep cases with zero mapped hits in the training frequency divisor. Use mapped cases for fitting. The 2,094 eligible case identifiers are distinct across the six projects.
5. Leave out a complete TSS for each evaluation. Classify a gene as rare if its training frequency is strictly below 1%, including features absent from training. Recompute all training-dependent counts and scaling. Rank held-out cases with both common and rare mapped hits. Require at least three informative sites, at least ten distinct paired people of each class and both labels plus observed common and rare features in every training split.

In the flow table, primary, allowed, known and eligible count successive groups of people. Positive is a subset of eligible. Mapped counts people contributing at least one mapped gene. The sites column counts mapped TSS codes. The people column counts mixed profiles. The paired people column counts those contributing comparisons. The minimum training count uses all eligible cases in the smallest training split. The transfer row repeats the READ selection with the COAD training count. Do not add this row to totals.

### Why the rectal study has two entries

The primary READ site-out comparison is unsupported. Its largest site contains 67 of the 149 eligible cases, leaving 82 in training. One observed hit in 82 cases is above the 1% cut-off. Changing the threshold would change the question.

The separate COAD → READ test trains each arm once on 426 COAD cases. The code rejects shared case identifiers or TSS codes between projects. It uses COAD alone to set frequency thresholds, scale counts and estimate the model. The fitting code receives placeholder labels for the test set. True READ outcomes enter only the evaluation. Of 149 eligible people, 146 met the mixed-profile rule and 140 contributed pairs. One TSS supplied 81.6% of the 1,206 pairs. These are different projects within TCGA. Replication by another data programme is still needed.

## Models and interpretation

The [engine](../genedock/engine.py) retains the V3 kernel ridge fit with penalty 10 and a free intercept. The baseline or anchor includes common gene and pathway similarity and standardised log counts. Direct adds rare gene and pathway similarity. Graph adds rare similarity after propagation over the two fixed reference networks. Diagonal adds only the direct rare kernel diagonal. The graph comparison with diagonal is a sensitivity check because the graph and direct diagonals may differ.

The graph calculation uses symmetry to project from pathway columns once. Multiplying by a profile matrix gives the same linear projection as walking from each profile. The forward-walk check in the shared engine, a second ridge solver and a separate pair counter check the main analysis. Site-wise predictions also pass a held-out label-flip check. No mutation identities or individual scores are exported.

- **Primary measure.** Within each site compare every eligible positive with every eligible negative. A higher score on the positive earns one point. Ties within 1e-12 earn half. Sum points and divide by total pairs. The primary difference is direct minus anchor AUROC. A change of 0.005 corresponds to five additional ranking points per thousand pairs. Pairs share people.
- **Concentration.** Pair weighting gives sites with more opposite-label pairs more influence. The equal-site contrast averages site-specific differences. Effective sites equals one divided by the sum of squared pair shares. An omitted-site range drops one informative site from scoring at a time, holding predictions fixed.
- **Fixed 95% intervals.** Use the same 10,000 seeded site resamples for all comparisons within an analysis. Report percentile limits. Holding predictions fixed omits uncertainty from fitting and changing feature membership.
- **Refit 95% intervals.** Delete one mapped site and repeat site-out fitting across the remaining sites. Recheck training support and recompute mixed membership. Use the site jackknife standard error with a t multiplier on the number of mapped sites minus one degrees of freedom. A shared two-site exclusion avoids duplicate fits. All deletions passed in LUAD, COAD, PRAD and OV. Only 7 of 23 passed in PAAD, so no PAAD refit interval is reported. The transfer check does not refit on target data.

Point estimates and intervals use unrounded scores. Machine-readable numbers round to seven decimal places. The report rounds again for display. Interval estimates are approximate, particularly for small numbers of effective sites, changing eligibility and highly unequal sites. The separate endpoints, multiple comparisons and sensitivity analyses are descriptive. There is no pooled winner or clinical decision rule.

## Reproduce the series

Use the extracted project root as the working directory. All output paths must be new and outside the source. Standard-library checks and report regeneration require CPython 3.12.

```sh
python -B -m genedock verify --strict
python -B -m genedock.series verify
python -B -m genedock.series tables ../series-tables
```

The following optional command contacts UCSC Xena and its GDC storage bucket. It saves roughly 16 MB of data outside this repository. Check [provider terms](../NOTICE.md) before downloading. If a source has changed, obtain the exact pinned version under its terms. Editing expected digests would invalidate this comparison.

```sh
python -B -m genedock.series fetch ../series-input
```

For fitting, install the [pinned dependencies](../requirements.txt), follow [the reference graph guide](GRAPH.md) and set both graph environment variables. Supply exactly the 24 pinned files. Run the following offline.

```sh
python -B -m genedock.series run ../series-input ../series-refit
```

Full refitting can take several minutes and needs several GB of available memory. The command checks all aggregate outputs against the release and writes only a matching report. If it stops, check the graph, file hashes and dependency versions. To explore a different cohort, threshold or outcome, start a separate [study](STUDIES.md) and record the design change. Keep inputs, working data and study identifiers outside version control.
