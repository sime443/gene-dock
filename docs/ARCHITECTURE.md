# How Gene Dock runs a comparison

![Local analysis trains on other sites and scores the held-out site. The report builder uses saved totals without fitting models.](architecture.svg)

## Follow a local run

1. **Choose the input.** A demo generates fictional profiles and a toy graph. A private study reads sealed participant and gene tables, a study definition and a verified reference graph. An import record accompanies new MAF imports. Keep all study inputs and the graph outside the checkout.
2. **Check who can be scored.** Gene Dock checks the training labels, gene frequencies and eligible pairs. With the graph configured, the study check can also forecast how many pairs support model selection before fitting. A site with only one outcome among eligible people contributes no pairs.
3. **Hold out one collection site at a time.** Use the other sites to define common and rare changes and fit the models. When selection is enabled, choose models within the training sites. Score the held-out site and repeat. The four fixed models are the default.
4. **Compare the rankings.** Pair eligible people with opposite recorded outcomes at the same site. A correct ordering earns one point and a tie earns half. Dividing the points by the number of pairs gives the pair-weighted within-site AUROC. People can occur in multiple pairs.
5. **Review the output locally.** Open the HTML summary and check the CSV tables. For real studies, keep receipts and private outputs local. Review the rounded files in a fixed or adaptive study’s `share/` folder before considering release. Keep the complete site and robustness reports private. See [run receipts](RECEIPTS.md) for verification and demo exceptions.

The [five-minute walkthrough](../DEMO.html) uses a site comparison with 160 fictional profiles at eight sites and 766 pairs. The browser shows the example without running Python. The [site guide](SHIFT.md) explains how to run the calculation yourself. If every pair uses the baseline fallback, the study has no evidence about the selectors.

## Find the code

| Task | Starting points |
| --- | --- |
| Generate the demo and assign eight sites | [Synthetic profiles](../genedock/studies/synthetic.py) and [demo_study](../genedock/studies/adaptive.py) |
| Read a sealed study and verify its graph | [Inputs](../genedock/studies/inputs.py), [graph loader](../genedock/cohort.py) and [graph setup](GRAPH.md) |
| Count eligible pairs and forecast selection support | [Preflight checks](../genedock/studies/preflight.py) |
| Compare fixed models or select within training sites | [Fixed comparison](../genedock/studies/analysis.py) and [nested selection](../genedock/adaptive/selection.py) |
| Trace the site comparison from scoring to output | [Analysis](../genedock/shift/analysis.py) and [local reports](../genedock/shift/local.py) |
| Check a run against its saved receipt | [Run verification](../genedock/studies/receipt.py) |

## Rebuild a published report

The [ovarian audit](AUDIT.md) has a separate route. The [report builder](../genedock/audit/results.py) checks the [saved aggregate results](../audit/results/summary.json), including the case counts and arithmetic, then recreates the HTML and CSV files. This requires neither individual records nor model fitting. A full refit requires the original external inputs and graph. [Independent validation](VALIDATION.md) asks a different question about performance on a previously unused cohort.
