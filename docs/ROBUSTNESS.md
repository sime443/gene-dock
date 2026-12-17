# When should the selector fall back?

[Open the report](../robustness/results/index.html) · [Paired results](../robustness/results/comparisons.csv) · [Source files](ADAPTIVE.md)

Neither new rule improved pair-weighted AUROC over the four-choice Reference selector in any of seven supported comparisons. The internal pancreatic study supplied no supported pairs for selection. The default four-model workflow stays unchanged.

## A worked example

From the extracted folder with CPython 3.12 and the [dependencies](../requirements.txt), use a fresh output folder outside the project.

    python -B -m genedock.robustness demo COAD ../colon-demo

Open ../colon-demo/index.html. All 33 study codes use the same 160 fictional profiles, eight invented sites and 766 pairs as the adaptive demo. The four-model demo uses a different site grouping. Comparing these demos cannot measure an improvement.

For a real study follow the [study instructions](STUDIES.md) to prepare and seal the two tables and outcome definition. Configure the [verified graph](GRAPH.md). Use a cohort available for development. Keep any target reserved for independent testing separate.

    python -B -m genedock.robustness study COAD ../colon-input ../colon-review

**Keep the whole output private.** The HTML includes outcome labels. The receipt includes study definitions, input hashes, graph hash, counts and output checksums. Split tables can reveal small groups.

## How to read new local output in V3.7

The V3.5 public files remain unchanged. New local reports show the outcome direction, absolute AUROCs, paired changes, support, number of differing choices, people and pairs together. A site with no opposite-outcome pairs can still matter for training. Check the full private run with `python -B -m genedock verify-run ../colon-review`.

- **site-flow.csv** retains every site in the roster. Follow each label from eligible people to mapped profiles, mixed profiles and paired people. Loss columns distinguish no supplied hits, all hits unmapped, a missing hit type and no opposite group at the site. The `site_key` is stable for the same sealed roster across the [site report](SHIFT.md) and selection diagnostics. Never join reports by split number. Site keys can link files and belong only in private analyses.

- **splits.csv** shows each decision, its training evidence and each model's points. The local split number follows evaluation order. The four inner_vs_anchor columns give the Adaptive gain over baseline on inner validation data weighted by pairs, then by sites, followed by the minimum of each measure over single scoring-site omissions. The reference columns repeat this against Reference. Blank margins indicate insufficient support. Points are blank if there were no eligible test pairs or a rule lacked selection support. Only sites with at least one mapped profile have a split.
- **diagnostics.csv** compares inner and held-out differences only for scored decisions where Adaptive differed from the comparator. The inner estimate averages training margins using the number of outer pairs per decision as weights, solely for description after selection. The test estimate is the observed difference on those pairs. Overall results appear in **comparisons.csv**.
- **scores.csv** gives scores for each model and rule. Largest-site points are available only when one site contributed the most pairs. If there is a tie, inspect all tied sites in **splits.csv**. Selector points for a site without selection support are unavailable.
- **choices.csv** counts changes relative to Adaptive. A model switch can leave rankings unchanged. A site with no pairs can still receive a decision.
- **coverage.csv** distinguishes selection from unsupported baseline fallback. When all scored pairs fall back, selector effects and scores remain blank. Partially supported totals include baseline predictions on fallback pairs. Use fixed scores separately.
- **receipt.json** matches the HTML run code to the study and output files. The demo uses a fixed run code.

Local 95% intervals for differences hold predictions fixed. They use all ordered resamples through six scoring sites. With more sites, the program uses 10,000 draws in a label-independent order for each comparison. Omission ranges show how the estimate changes with one site removed from scoring. Neither method includes refitting uncertainty.

## Selection and scoring

The [13 candidates](ADAPTIVE.md) and fitting settings are unchanged. Reference selects among baseline, exact genes, pathways and direct blend. Adaptive selects from all 13. The default local workflow simply displays four fixed models.

1. Reserve a site for outer scoring. Each remaining site supplies inner predictions fitted without the outer site or that inner site. Recompute rare and common features on training rows. Each two-site exclusion shares a fit between the two possible roles.
2. Require valid inner training folds, three informative inner validation sites and at least ten paired people per class. Every rule falls back to baseline on unsupported decisions.
3. In each original menu consider candidates that improve on baseline under both pair and equal-site weighting. Baseline remains available. Choose the largest sum of the two AUROCs, resolving ties in the original order.
4. **Guarded** retains the Adaptive choice only if its gain over baseline is stable. Otherwise use baseline. **Restricted** applies the same comparison against Reference and falls back to Reference. These are separate experiments. Require strict improvement under both weightings across all validation sites and after omitting each site's scores in turn. Predictions stay fixed. The check uses exact half-points and rational arithmetic. A tie fails.
5. Score each choice on the outer site. Each correctly ranked pair earns one point, a tie earns half. Divide the net point change by all scored pairs to obtain the change in pair-weighted AUROC.

Colon-to-rectum transfer uses one choice on colon and scores within rectal sites. Each CPTAC-3 study uses a single choice from its TCGA source. Target labels are masked during fitting. CPTAC-3 pairs are pooled because comparable site labels were unavailable. Internal pancreatic fallback and supported pancreatic transfer can coexist because their training folds differ.

## Interpretation

In the frozen V3.5 results, intervals resample scoring sites 10,000 times, or people within outcome class for CPTAC-3. The public tables break largest-site ties in evaluation order. The omission range removes each outer site's scores in turn. Both procedures hold predictions and choices fixed. They exclude uncertainty from refitting. Earlier development used these same studies, and multiple comparisons were made. The findings remain exploratory.

In colon cancer Adaptive used baseline on 5,640 of 6,606 pairs. For the remaining decisions its mean inner gain of +0.00427 reversed to a test loss of 0.01449 across 966 pairs. Restricted recovered two points overall, but its advantage over Adaptive reversed with equal site weights. In ovarian cancer Restricted recovered 73 points against Adaptive and still trailed baseline by 32. These results cannot establish why sites differ, justify excluding a site or establish clinical benefit.

## Reproduction

Use the standard library to check and recreate the seven saved files.

    python -B -m genedock.robustness verify
    python -B -m genedock.robustness tables ../rebuilt-comparisons

For a full refit see the [input guide](ADAPTIVE.md) for the 24 TCGA files, four CPTAC-3 files and graph. Review [data terms](../NOTICE.md). Use separate, unlinked input folders and a new destination.

    python -B -m genedock.robustness run ../tcga-series ../cptac ../refit --jobs 4

One worker is the default. Up to four are supported. The offline refit writes outputs only on a full match. The input data, graph and individual scores are excluded from the distribution.
