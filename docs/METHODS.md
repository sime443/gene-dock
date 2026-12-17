# How the frozen breast benchmark works

For other projects, see the [independent study workflow](STUDIES.md).

Gene Dock tests whether the identities of rare gene hits improve the ranking of recorded estrogen receptor (ER) status after accounting for common hits and counts. The primary comparison adds direct rare features to a fixed baseline. Graph propagation is a separate comparison.

## Cohort and evaluation population

The [input list](../inputs.json) specifies the TCGA-BRCA whole-exome calls, their metadata and two clinical tables. [Cohort assembly](../genedock/cohort.py) matches primary specimens with matched somatic status to records with female sex, neoadjuvant treatment history recorded as “No” and a positive or negative ER immunohistochemistry result. For each eligible person, it chooses the lexicographically first eligible full specimen barcode before filtering by effect and graph coverage. Each distinct gene symbol with a qualifying effect contributes at most one hit.

Hold out each of the 35 tissue-source sites in turn. For each gene, divide the number of people reporting a hit by the number of eligible people in the training sites, using the full training denominator before filtering on graph coverage. A frequency strictly below 1% defines a rare gene. Apply that fold's definitions to both training and test profiles. Fit on all training profiles with a mapped hit.

A **mixed profile** has at least one common and one rare mapped hit under its held-out definition. The evaluation population has 891 mixed profiles. Of these, 869 contribute to 9,109 opposite-class pairs across 22 informative sites. The outcome is recorded at the person level. A missing hit cannot establish verified absence, and the records do not establish that the ER assay used the sequenced specimen.

## Similarity and fitting

Each [kernel](../genedock/engine.py) is a matrix of similarities between profiles. Kernel ridge regression uses a free intercept and penalty 10. Shared terms retain their weights when a feature is added.

| Term | Construction |
| --- | --- |
| C, common hits | Average the cosine similarities of binary gene vectors and their direct pathway projections. For pairs where both projections are empty, substitute gene similarity for the pathway term. |
| R, rare hits | Apply the same construction to the rare genes in that fold. |
| B, counts | Count distinct common, rare and unresolved symbols. Transform with `log(1 + count)`, then standardize using training means and population standard deviations. Set constant training features to zero. Divide the resulting linear kernel by three. |
| G, propagated rare hits | Average the cosine similarities of rare pathway projections after propagation on the physical interaction and unsigned co-essentiality layers separately. |

The pathway matrix P uses inverse pathway size for each membership in a pathway containing 5 to 250 retained genes. Given rare incidence X and symmetrically normalized adjacency S, the [network calculation](../genedock/network.py) evaluates `X × 0.30 × (I − 0.70 S)⁻¹ × P`. Isolated genes have identity transitions. See [graph construction](GRAPH.md) for the reference inputs.

The anchor uses C + B. Direct adds R and graph adds G. A diagonal control adds only the diagonal of R, so a gain over it tests whether cross-person similarities help beyond changing the training diagonal. Scaling controls use C/2, (C + R)/2, (C + G)/2 and C/2 + (R + G)/4. Comparing C + R against C keeps the common kernel fixed without counts. Other controls separate gene and pathway features or remove genes unseen in training. Masking unseen genes also changes normalization, which limits causal interpretation.

## Scoring and uncertainty

A higher score ranks a profile toward recorded ER-negative status. Within each site, compare every ER-negative profile with every ER-positive profile. Award one point for correct ordering and half a point for an absolute score difference at most `1e-12`. Total points divided by total pairs gives the primary AUROC. Compare models on the same pairs. Equal-site AUROC gives every informative site the same weight. Stepwise average precision uses all mixed profiles. The table rounds these two secondary measures to three decimals. The research screen uses the unrounded estimates.

- **Fixed predictions.** Draw informative sites with replacement 10,000 times, sharing each draw across models. Use the 2.5th and 97.5th percentiles of the paired AUROC differences.
- **Full refits.** Delete one site at a time, rebuild training frequencies and count transformations, and refit the remaining folds. Recompute mixed membership after each deletion. For m deletions, the jackknife variance is `(m − 1) / m` times the sum of squared deviations of deletion estimates from their mean. Center the approximate 95% interval on the full estimate using a Student t multiplier with m − 1 degrees of freedom.
- **Sensitivity checks.** Change the penalty to 1 or 100, or the frequency cutoff to 0.5% or 2%, while evaluating the original 1% mixed profiles.
- **Score reassignment.** Shuffle the held-out rare contribution 999 times within site and exact rare count, then separately within site, TP53 status and rare-count bands with boundaries at 10, 30, 60 and 100. Keep fits fixed and share permutations across models. The add-one rate is the number of shuffles matching or exceeding the observed gain plus one, divided by 1,000. This is a diagnostic of score assignment. The random seed is 638042 with separate streams.

The [count review](../genedock/counts.py) was exploratory and followed inspection of the primary results. It varies the weight of B across 0, 0.01, 0.1, 1 and 10 and checks individual count terms and the common-plus-rare combination. In the subset checks, each retained term keeps its one-third weight. These checks do not select a new primary model.

## Interpretation

A challenger must improve on the anchor and the diagonal control, have a positive lower refit bound against the anchor, and show nonnegative changes in equal-site AUROC and average precision. The graph challenger must also beat direct. Neither challenger passed.

Pairs share profiles and sites. The intervals are descriptive, and eligibility can change under deletion. TCGA-BRCA has been used repeatedly for development. Independent validation remains outstanding. These rankings have no established clinical use.
