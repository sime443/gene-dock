# Why rankings differ between sites

[Open the offline report](../shift/results/index.html) · [Compare study profiles](../shift/results/profiles.csv) · [See all results](../shift/results/)

## Public V3.6 results

The frozen study adds a diagnostic layer to the [V3.5 comparisons](ROBUSTNESS.md). It keeps the same 13 fixed candidates, four selection rules, training folds, outcomes and pairs. No measurement from a held-out site's data changes the model choice. The ordinary four-model workflow remains the default.

**Main finding.** One ovarian site accounted for the overall disadvantage of Adaptive against Reference. Even within the large group whose rare genes were generally represented in training, rankings differed. A simple split by overlap with training is insufficient to explain the site gap. We cannot infer a laboratory problem or a biological cause from these data.

### Try it

Extract the ZIP, open START.html and choose Site differences. Running an analysis requires [CPython 3.12 and the dependencies](../README.md#install-dependencies-and-run-tests). From the extracted folder, use a new destination outside the project.

    python -B -m genedock.shift demo OV ../demo-OV-shift

Open ../demo-OV-shift/index.html. All project codes use the same fictional cohort of 160 profiles. Its eight sites and 766 pairs match the V3.5 diagnostic demo. Changing the code does not create a disease-specific simulation.

For your own research, [prepare, seal and check the study](STUDIES.md) and configure the [reference graph](GRAPH.md). Use an exploratory cohort. Keep a study reserved for an external test unexamined until its planned evaluation.

    python -B -m genedock.shift study OV ../study-input ../site-review

**Keep the entire local output private.** The HTML includes the endpoint and labels. The receipt includes input and output hashes, counts and a run code. The private sites.csv gives training and test values for scoring sites, ordered by the internal site index with uninformative sites omitted. It contains no case or site names. Small groups may still be identifiable. Missing clinical fields remain blank because the local tables begin after eligibility and supply no age, gender or discarded records. The program never estimates these from other fields.

## Local reporting in V3.7

V3.7 leaves the V3.6 public report and tables intact. The following changes apply to new local reports. Keep the entire folder private. Run `python -B -m genedock verify-run ../site-review` to check the output inventory and digests.

1. Start with **Who reached scoring?** The report and `site-flow.csv` count each person in the supplied roster once at each applicable stage, separately by outcome. Exclusions distinguish no supplied hits, hits that all failed mapping, mapped profiles without both hit types, and mixed profiles with no opposite label at the same site. A site can lose people for more than one reason. Any available [import counts](MAF.md) precede these stages. Empty profiles alone cannot establish assay coverage.
2. Use `site_key` to match `site-flow.csv` to `sites.csv` and the [selection diagnostics](ROBUSTNESS.md) for the same roster. Keys derive from the sealed participant table and internal site index. A changed roster can yield different keys. Row numbers and split numbers are local ordinals. Keep all these keys private.
3. Read supported pairs and the number of scoring sites where Adaptive and Reference chose different models. When none of the scored pairs supports selection, selector scores and changes stay blank, even if fixed comparisons are available. For partial support, the overall estimates include the fallback predictions and unsupported individual sites have blank selector effects. Check `supported_pairs` in `overlap.csv` before interpreting a group.
4. Use `scores.csv` for absolute scores. The HTML and `contrasts.csv` show pair-weighted and equal-site changes and 95% intervals for changes. These intervals keep predictions fixed, resampling all ordered draws through six scoring sites and 10,000 draws with a label-independent order above six. Each comparison uses its own ordering. The one-site omission range is a separate sensitivity check.
5. When several sites tie for most pairs, the report gives their observed range. The CSV records `largest_sites`, `largest_available`, `largest_low` and `largest_high`. The singular `largest`, `rest` and decomposition fields stay blank. A site or group with no selection support has no reported selector effect.

## How to read the public results

### 1. Compare like with like

Choose a comparison in the report. A positive change in AUROC favours the first method. One correctly ranked opposite-outcome pair earns one point and a tie earns half. Divide the difference in points by the number of pairs. Each person may contribute to many pairs.

- **Adaptive vs Reference** asks whether a wider menu improves on selection among four methods without network propagation.
- **Adaptive vs baseline** compares selection among all 13 methods with a single model of common changes and counts.
- **Exact genes vs baseline** isolates adding identities of rare genes.
- **Genes and physical network vs exact genes** compares a fixed equal blend with exact genes alone.

In the TCGA pancreas analysis all scored pairs used baseline fallback. Zero change for a selector is unavailable evidence for selection. Fixed methods can still be compared. The two CPTAC-3 transfers lack usable target collection sites, so only pooled comparisons are available. No countries, sequencing laboratories or artificial sites substitute for missing collection codes. One colon decision supplies all rectal sites. The same source may be used in multiple analyses.

### 2. Follow records from intake to scoring

[Study profiles](../shift/results/profiles.csv) start at the original cohort-specific eligibility screen. [Matching by outcome](../shift/results/matching.csv) records the counts in each class.

| Field | Population and calculation |
| --- | --- |
| allowed | Distinct people after the original specimen and study filters, before classifying the endpoint. The TCGA and CPTAC-3 inclusion rules differ. |
| known | Allowed people whose recorded outcome can be assigned to either class. Unclassifiable values include both missing and out-of-rule values. |
| eligible | Classified people with a usable mutation-record match under the frozen rules. A usable record need not include a mapped coding gene. |
| missing_outcome and missing_calls | Unclassified divided by allowed, and unmatched divided by known, respectively. |
| age and age_missing | Mean reported age at earliest diagnosis in years, and fraction missing among eligible people. |
| female and positive | Fraction recorded female among reported female or male values, and fraction with the first outcome among eligible people. |
| median_hits and unmapped | Median number of distinct mapped coding genes per eligible person, including zeros. The unmapped fraction divides unmatched gene symbols by the total of unmatched symbols and distinct mapped genes. |
| mixed | Fraction of eligible profiles with both common and rare mapped changes. Internal test profiles use their own site's training fold. Transfers use source frequencies for both populations. |
| people and pairs | [Coverage](../shift/results/coverage.csv) counts distinct people contributing a scored pair and all eligible opposite-outcome pairs. |

The ovarian analysis had 583 allowed cases. Of 578 classifiable outcomes, 177 had no usable match. The unmatched fractions were 25/88 for stage IV and 152/490 for stages I–III. Of 401 matched people, 368 contributed comparisons. The absent records have no known prediction performance. These losses could reflect linkage, availability, filtering or other factors. Gene counts cannot tell us sequencing depth, callable regions, assay sensitivity or how consistently individual centres recorded outcomes.

### 3. Inspect site differences

[Associations](../shift/results/associations.csv) compare the absolute difference in each profile measure between an informative site and its training population with that site's signed AUROC change. Other sites form the training population for internal studies. Colon is the training population for every rectal scoring site. Clinical denominators retain otherwise allowed people from sites with no eligible cases.

Each site counts once. A negative Spearman correlation means a bigger difference coincided with a smaller relative gain. It does not by itself indicate worse absolute performance. Values are rounded to ten decimals for rank ties. At least five complete sites and varying inputs are required. Each omission reranks the remaining sites, requiring at least four. Blank estimates indicate unavailable comparisons. Check the number of defined omissions, especially when some sites tie.

The ranges are sensitivity checks with fixed predictions, not confidence intervals. The comparisons share training data. Small sites, multiple exploratory analyses and changes in outcome prevalence can produce unstable associations. No association is a treatment rule or a reason to discard a centre.

### 4. Check whether rare-gene overlap accounts for the gap

Training data alone define common genes at or above 1% of eligible profiles. An absent gene is rare and unrepresented. A mapped rare gene counts as represented when it also appears in at least one training profile. Matching concerns gene identity, not an identical mutation.

First we counted pairs where both people had any represented rare gene. This covered all 2,308 ovarian pairs, so we added an exploratory half-overlap check. For each person, divide represented rare genes by all mapped rare genes. In [overlap.csv](../shift/results/overlap.csv), both, one and neither indicate how many members of each pair reached at least half. This threshold changes no fitted model or inclusion rule. Cells with no pairs have no AUROC. Small cells can be unstable.

[Contrasts](../shift/results/contrasts.csv) compare the site with the most pairs against all remaining sites combined. The first site in evaluation order resolves a size tie. For each band let the two pair proportions be p and q and their corresponding AUROC changes be a and b. The symmetric split of the largest-minus-rest gap is the sum of two contributions.

- Pair composition sums (p − q) × (a + b) / 2 across bands.
- Within-band performance sums (p + q) × (a − b) / 2 across bands.

An empty band on both sides contributes nothing. A band present on only one side prevents a complete split. No rate is imputed. The absolute composition term cannot exceed the sum of the absolute proportion differences, since each change lies between −1 and 1. This is at most twice the fraction outside the “both” band on the side with the larger such fraction. A conservative bound uses everyone outside that band divided by the smaller side's pair count, multiplied by two and capped at two.

For ovary, 10 pairs fell outside “both”. The smaller side had 974 pairs. The bound is 2 × 10 / 974, or 0.02054 rounded up. The observed absolute difference in Adaptive minus baseline was 0.06805. This specific grouping cannot account for the entire gap. Other aspects of representation, recruitment and measurement remain unresolved.

## Reproduction

For a standard-library check and a byte-identical rebuild from public aggregates, use the following commands.

    python -B -m genedock.shift verify
    python -B -m genedock.shift tables ../rebuilt-sites

For a full numerical refit follow [the frozen data guide](ADAPTIVE.md) and [terms](../NOTICE.md). Supply the unchanged 24 TCGA and four CPTAC-3 files, the external reference graph and a new output directory separate from all inputs.

    python -B -m genedock.shift run ../tcga-series ../cptac ../refit-sites --jobs 3

The default is one worker and the maximum is four. A full run checks source bytes, training choices, previous score totals, clinical intake and site results before exporting the nine public files. The raw data, individual scores, group identifiers and graph are excluded from the release. No additional external prostate study was run.
