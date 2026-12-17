# V3.7 | Ovarian records and ranking sensitivity

[Open the offline report](../audit/results/index.html) · [Compare the runs](../audit/results/comparisons.csv) · [Inspect record counts](../audit/results/intake.csv)

This exploratory audit checks two separate issues in the previously examined TCGA ovarian study. Which clinical records have a usable match in the supplied mutation file? Among matched people, what changes if another eligible record is used? The recorded outcome is stage IV versus stages I–III. The earlier evaluations, default workflow and study thresholds stay unchanged. Nothing here establishes clinical utility, specimen quality or performance in a new population.

## Follow the denominator

The [flow table](../audit/results/flow.csv) starts with classifiable outcomes. A potential pair consists of two people at the same site with opposite outcomes. Pair counts at early stages describe possible combinations, including people without usable mutation records. Performance is calculated only at the final stage.

| Stage | People | Positive | Negative | Sites | Sites with both labels | Within-site pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Classified | 578 | 88 | 490 | 20 | 14 | 4,556 |
| Matched | 401 | 63 | 338 | 20 | 13 | 2,340 |
| At least one mapped gene | 401 | 63 | 338 | 20 | 13 | 2,340 |
| Common and rare hits | 397 | 63 | 334 | 20 | 13 | 2,308 |
| Contributed to scoring | 368 | 62 | 306 | 13 | 13 | 2,308 |

The original eligibility screen allowed 583 people. Five had no outcome class under the recorded definitions. Of the remaining 578, a usable mutation match was absent for 25 of 88 positives and 152 of 490 negatives. The matching check finds three mutually exclusive states.

| Observation in these files | People |
| --- | ---: |
| No participant match in either sample or tumour barcode field | 164 |
| Eligible sample row with blank tumour barcode, gene and effect | 12 |
| Matching participant with entries only for another specimen type | 1 |
| **Total unmatched** | **177** |

These observations cannot distinguish an unsequenced specimen from incomplete files or establish why a field is blank. They do not justify assigning zero hits or guessing a score. The 29 people with mixed profiles who did not reach scoring had no opposite-label partner within their site. The scoring rules are described in the [study guide](STUDIES.md).

## Compare two record choices

An aliquot is a portion of a sample. The intake check uses the same study filters as the frozen [series](SERIES.md). When there are two eligible tumour aliquot barcodes, the original evaluation picks the first in text order. The audit also tests the last. The same rule applies to every person, regardless of outcome or model score. There is no quality ranking between the barcodes.

Fifty-five of 401 matched people had two eligible barcodes. All 55 had different mapped gene sets under the two rules. The median Jaccard similarity was 0.73913, calculated as the number of genes in both sets divided by the number in either set. Of the 368 people who contributed to scoring, 50 had two records. At least one such person appeared in 637 of 1,334 pairs at the largest site and in 179 of 974 pairs elsewhere. A pair containing two such people counts once.

| Run | Training records | Held-out records | Model decisions | Adaptive minus Reference, points |
| --- | --- | --- | --- | ---: |
| original | First | First | Original selection | −73 |
| held_out | First | Last | Original selection | −90 |
| refitted | Last | Last | Original selection | −94 |
| reselected | Last | Last | Selection repeated | −146 |

Each *first* or *last* rule changes only people with two eligible records. Each scoring site is held out in turn. The held-out-only check preserves every training row for that fold. Refitting changes the coefficients and training transformations. Reselection also repeats the training-only nested comparison. Adaptive chooses among 13 fixed recipes. Reference chooses among four. The single baseline uses common changes and counts and is labelled `anchor` in the files.

The program checks aligned outcomes, site membership, mapping and each person's eligibility mask before computing a single common set of pairs across all four runs. It stops if the masks differ. This guards against two equally sized groups containing different people. Each correct ordering earns one point and a tie earns half. Divide a net points change by the corresponding pair count to obtain the change in AUROC. A participant can appear in many pairs.

All runs use exactly the same 368 people and 2,308 pairs. In the final run, Adaptive lost 33 points and Reference gained 40 compared with their original scores. Each selector changed its choice at 5 of the 13 scoring sites. The [choice table](../audit/results/choices.csv) counts each selector separately. The two sets of sites may overlap. Its last column marks a changed choice at the unique largest site with 1. The [comparison table](../audit/results/comparisons.csv) contains absolute scores, net points and AUROC differences for all pairs, the largest site by pair count and the other sites together.

The four runs are post hoc comparisons on reused records. Changes across runs can include both training and test effects. The order of these checks does not define separate causal contributions. Keep the original result and the sensitivity results together. Before testing a new cohort, specify a record rule independently of target performance. A record choice cannot recover missing coverage or establish why research sites differ.

## Reproduce the audit

Start at the trusted V3.7 source root. With the standard library alone, verify the six aggregate files and rebuild the report and tables from the pinned [summary](../audit/results/summary.json).

```sh
python -B -m genedock.audit verify
python -B -m genedock.audit tables ../audit-tables
```

For a complete offline refit, use the [numerical dependencies](../requirements.txt), the [verified graph](GRAPH.md) and the four unchanged TCGA-OV files listed in the [series catalogue](../series/inputs.json). A full verified series directory also works. The command checks the four ovarian objects, the frozen study design and the preceding results. Use new output directories outside the source and input trees. Consult the [data terms](../NOTICE.md) before acquiring the inputs.

```sh
python -B -m genedock.audit run ../tcga-series ../audit-refit
```

The refit uses the existing nested selection and scoring code. A mismatch with the pinned aggregates stops the export. These commands never download data. No source rosters, original identifiers, per-person predictions, site names or graph files appear in the six outputs. For local research groups, the [site comparison workflow](SHIFT.md) and [local import instructions](MAF.md) describe the information that can be recovered from local tables. The ovarian audit is specific to this frozen evaluation.
