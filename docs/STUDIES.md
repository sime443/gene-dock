# Run a local cancer study in Gene Dock V3.7

Use one project, a recorded binary outcome and real collection sites. Gene Dock compares how well different models rank two groups within each site. Choose the analysis that answers your question before looking at the scores.

| If you want to… | Choose | What you get |
| --- | --- | --- |
| Compare four predefined models on your data | `studies run` | Anchor, direct, graph and diagonal models |
| Test whether offering network models improves selection | `studies run --adaptive` | 13 fixed candidates, two selection rules and their paired comparisons |
| Investigate differences between sites | [Study profile checks](SHIFT.md) | Private site results and rare-gene overlap diagnostics |
| Examine fallback decisions and site effects | [Selection diagnostics](ROBUSTNESS.md) | Private comparison of four selection rules and 13 candidates |
| Explore either workflow without study files | `studies demo` with or without `--adaptive` | A self-contained fictional example for the selected mode |
| Inspect the published comparisons | [Open the offline report](../adaptive/results/index.html) | The original V3.3 results explained in V3.4 |

The [33 project profiles](../studies/README.md) supply codes, catalogue links and design prompts. You provide the study data and outcome definitions. A profile does not guarantee that the necessary measurements, sites or numbers of people are available.

The [breast benchmark](METHODS.md), [six-project series](SERIES.md) and [published adaptive comparisons](ADAPTIVE.md) have their own fixed inputs and rules. Even a local BRCA study uses your own outcome and eligibility criteria. Running a local study leaves the published results unchanged.

## 1. Try both modes offline

Install the [dependencies](../requirements.txt) following the [README](../README.md). Use CPython 3.12 from the extracted project root. Choose a **new** output folder outside the repository for each command that creates files. The examples place folders beside the checkout.

```sh
python -B -m genedock studies list
python -B -m genedock studies show LUAD
python -B -m genedock studies demo LUAD ../luad-demo
python -B -m genedock studies demo LUAD ../luad-demo-adaptive --adaptive
```

Open `../luad-demo/index.html` and `../luad-demo-adaptive/index.html`. Each demo writes four report files directly into its destination. The code generates all features, labels and a toy graph locally. No study downloads or reference graph setup are needed.

The demos share 160 fictitious profiles across all project codes. The four-model demo uses five sites of 32. The adaptive demo uses eight sites of 20. Excluding two sites for nested selection leaves 120 training profiles in the latter example, compared with just 96 in the former. With 96 people, a single observed hit already exceeds the 1% rarity threshold. The two site assignments produce different comparisons, so **do not infer an improvement by comparing demo scores**. Both demos are software examples with no biological interpretation.

## 2. Specify the research question

Record the eligibility criteria, how to choose one specimen per person, the outcome source and assessment time, and how to handle missing data. Use independently observed labels. Deriving an outcome from the same gene hits used to rank people can make a method look misleadingly effective.

For example, a researcher could test whether adding rare gene features improves the ranking of one prespecified pathology category above another in a single lung project. Confirm that the categories are comparable across sites and sufficiently represented.

- Keep LUAD and LUSC separate. A project code is never an outcome label.
- Give COAD and READ their own study definitions, even when investigating the same question.
- For LAML, preselect a consistent specimen source and time point. For GBM and LGG, document the classification used for the outcome.
- The workflow requires a binary outcome. It does not model censoring, time to an event or inherited disease risk. Do not use it to make individual clinical decisions.

Use only data you are entitled to analyse. Coded research data can remain sensitive. Keep any re-identification key separate from the study, in an appropriately controlled location. Exclude personal details from filenames, definitions and report labels.

## 3. Prepare the study directory

Choose **one** route below. Both create a private input directory containing `participants.csv`, `hits.csv` and `study.json`. New MAF imports also include `import.json`. Use ordinary files and directories without links. Keep source documents, analysis notes, reports and backup copies outside this directory. Substitute the same project code and paths throughout.

### Route A · Start with a table of gene hits

```sh
python -B -m genedock studies init LUAD ../luad-input
```

Fill the two header-only CSVs in UTF-8 without a byte order mark. Keep the headers exactly as supplied. Avoid extra columns and blank lines.

| File | Header | Rules |
| --- | --- | --- |
| `participants.csv` | `person_id,project,site,label` | One row per person. Use P plus six digits as a local ID, the uppercase project code, S plus three digits for a genuine collection site and a label of 0 or 1. |
| `hits.csv` | `person_id,gene` | One row per distinct person and qualifying gene symbol. Case matters. Every ID must occur in the roster. Keep people with zero qualifying hits in the roster only. |

For example, `P000001,LUAD,S001,1` is a fictional roster row and `P000001,DEMO0001` is a fictional hit. These illustrate formatting. One row cannot support analysis and the invented symbol will not map to the reference graph.

### Route B · Import an annotated somatic MAF

Prepare the roster and matching single-project files as described in the [MAF guide](MAF.md). The importer writes the two local CSVs and creates the study definition.

```sh
python -B -m genedock studies import-maf LUAD ../roster.csv ../filtered.maf.gz ../luad-input
```

Review all four files privately before sealing. Keep both generated tables, `import.json` and the prefilled import fields in `study.json` intact. The import record separates people with no row, filtered rows only, missing symbols and retained hits. Confirm study membership and sequencing coverage independently. A missing or filtered row cannot establish a biological zero.

Manually curated tables and older three-file imports remain usable. Their original file histories are unknown. Import the original MAF into a fresh folder for a provenance record.

## 4. Record and seal the outcome

In `study.json`, fill only the following fields. Use 1–120 printable characters per field without leading or trailing spaces. Give the two labels distinct descriptions.

| Field | What to enter |
| --- | --- |
| `endpoint` | The precise recorded outcome and when it was measured |
| `positive` | Meaning of 1, the group that should receive higher scores |
| `negative` | Meaning of 0, the comparison group |

Keep all checksum and import fields as supplied. Omit contact details, paths, sample identifiers and extra notes. A positive label has no universal medical meaning.

```sh
python -B -m genedock studies seal LUAD ../luad-input
python -B -m genedock studies check LUAD ../luad-input
```

Sealing checks structure, IDs, both outcome groups, site codes and the links between people and hits. It writes checksums for both CSVs and the canonical study definition once. Subsequent checks detect changes to the sealed data, including swapped label descriptions or a missing required import record. They cannot establish that an outcome is correct or authentic. For corrections, create and seal a fresh study folder.

## 5. Check feasibility and run the analysis

All four local research routes require the same [verified reference graph](GRAPH.md). Set `GENE_DOCK_GRAPH` and `GENE_DOCK_GRAPH_SHA256` in the shell used for these commands. Leave the graph outside the study folder. These commands run locally.

```sh
python -B -m genedock studies check LUAD ../luad-input --with-graph
```

The plain `check` in step 4 verifies the files, definition and digests. Adding `--with-graph` checks whether the four fixed models can be evaluated. It shows how many people reached each stage and counts the exact pairs and sites that can support selection in adaptive, robustness and shift analyses. These routes share the same inner support requirements. The check uses no fitted scores and writes no files. Keep its aggregate terminal output private.

To check one route, append `--method fixed`, `--method adaptive`, `--method robustness` or `--method shift`. The fixed route skips the inner checks. A full check holds out each site, then each additional site in turn. It tests training labels, gene frequencies and whether the remaining inner comparisons cover enough sites and distinct people in both groups. The count includes only outer pairs that actually contribute to scoring.

| Example forecast | How to proceed |
| --- | --- |
| 800/800 pairs supported | Every pair can test selection. The selectors may still choose identical models. |
| 576/1,088 pairs supported | Interpret the aggregate as selection on 576 pairs plus baseline fallback on 512. |
| 0/1,280 pairs supported | Selection is unavailable. Use fixed comparisons only. Five sites of 32 people leave 96 training people after holding out two sites. Even a single observed hit reaches 1%, so no observed hit qualifies as rare. |

Passing this check means fixed comparisons have the required structure. A successful command can still report partial or complete fallback. Read the selection status before interpreting a result. The check cannot verify the labels or guarantee that memory and statistical power are sufficient. The adaptive, robustness and shift commands also warn before fitting if selection is limited.

In Windows PowerShell, to use a previously verified graph, substitute its absolute path and its separately trusted 64-character file digest in this example.

```powershell
$env:GENE_DOCK_GRAPH = "C:\reference\graph.sqlite"
$env:GENE_DOCK_GRAPH_SHA256 = "<trusted SHA-256>"
python -B -m genedock studies check LUAD ../luad-input --with-graph --method adaptive
```

If a study is reserved for [independent prostate validation](VALIDATION.md), use only the format check and the separate binding process in that protocol. Keep the target unexamined for its planned comparison.

| If the check stops | What to review |
| --- | --- |
| No mapped features | Check gene symbols, annotation release and reference graph. |
| Missing groups or sites | Both outcomes must appear in every training split. At least three sites need eligible opposite-label pairs, with at least ten distinct people per label contributing across those sites. |
| Missing common or rare training features | Training needs observed examples of both. One hit in 100 reaches the 1% common threshold, so a training split with 100 or fewer eligible people cannot contain an observed rare hit. |
| No mixed profiles | A scored profile needs both common and rare mapped hits under its held-out definitions. Check coverage and eligibility. |

A failed check means the specified comparison lacks support. Do not invent sites, change labels or pool projects to force a result.

### Four fixed models

```sh
python -B -m genedock studies run LUAD ../luad-input ../luad-report
```

Open `../luad-report/private/index.html` for the local summary. The rounded report is in `../luad-report/share/index.html`. The anchor uses common gene and pathway similarities plus hit counts. Direct adds rare genes and their pathways. Graph adds network-projected rare similarity. Diagonal isolates the contribution from each profile’s own rare-feature similarity. See the [fitting rules](METHODS.md).

### Adaptive comparison

```sh
python -B -m genedock studies run LUAD ../luad-input ../luad-report-adaptive --adaptive
```

Open `../luad-report-adaptive/private/index.html` first. The rounded report is in `../luad-report-adaptive/share/index.html`. You can reuse the same sealed inputs for both modes. The output directories must be new and separate from the input directory. Neither may contain the other.

The adaptive calculation takes more work. With S mapped sites, it evaluates S outer splits and considers up to `S × (S − 1) / 2` additional pairs of sites. Eight sites give 28 possible pairs of held-out sites. Thirty-two give 496. One fit can serve both directions of a site pair. These are training splits, distinct from the pairs of people used for scoring. Memory use also grows with cohort size because the models compute similarities between profiles.

## 6. Interpret the scores

Both modes use the same eligibility rules. Frequencies are calculated outside the held-out site. Each eligible training person contributes to the denominator, even with no mapped hits. A gene is rare below 1%. Training uses people with mapped hits. Evaluation compares mixed profiles carrying both common and rare hits, within sites containing both labels.

One correct ordering of a positive and negative case earns one point. Ties earn half. Within-site AUROC is the fraction of possible points earned. Each difference subtracts the second model from the first. A person can contribute to many pairs. Pair-weighted results give more influence to sites with more pairs. The adaptive report also gives each informative site equal weight in a separate comparison.

The V3.7 local 95% intervals hold predictions fixed. Each comparison uses all ordered site resamples for up to six informative sites. Above six, it uses 10,000 reproducible draws after sorting site contributions independently of site names. The historical benchmark intervals are unchanged. They omit uncertainty from refitting models and making new selection decisions. Shared scores and differences are rounded separately to three decimal places. A displayed zero can conceal a small difference.

### What the adaptive rule chooses

The **reference selector** chooses among baseline, exact rare genes, unpropagated pathways and a direct blend. These four options differ from the four-model command above. The **adaptive selector** adds nine network variants. The [candidate list](../adaptive/design.json) defines all 13. Both rules use only training sites for selection. Neither sees held-out outcomes when choosing.

Within the outer training set, the software holds out each remaining site in turn. To replace baseline, a candidate must strictly improve both pair-weighted and equal-site inner scores. Among eligible options, the rule chooses the highest mean of those two scores, resolving ties by the declared order. Selecting baseline after a valid comparison is a supported choice.

**Read the support status first.** Each inner training split needs both outcome groups plus observed common and rare hits. The inner evaluation needs at least three informative sites and ten distinct paired people per outcome. If any of these checks fail, both selectors fall back to baseline for that outer split.

| Status in the adaptive summary | How to read the result |
| --- | --- |
| `supported` | Every scored pair had enough training support for selection. The two rules may still choose the same model. |
| `partial_fallback` | Only some pairs supported selection. Totals include the common baseline fallback on every other pair. Check `support.supported_pairs` against `support.pairs` in the private metrics before interpreting the difference. |
| `fallback_only` | No scored pair supported selection. The shareable report marks selector comparisons unavailable. Use only the fixed-model comparisons. A zero selector difference in private calculations reflects fallback and cannot demonstrate equivalent performance. |

Status concerns **scored pairs**. A decision for a site with no eligible pairs contributes nothing to that comparison. Three mapped sites alone cannot leave three informative inner sites after one is held out.

Start with adaptive minus reference to assess the benefit of offering network choices. Then compare adaptive with exact genes, the fixed physical-network blend with exact genes, and graph with unpropagated pathways. Each answers a different question. Choosing the highest fixed score after inspecting this study requires fresh data before making a performance claim. The local runs do not reproduce the public network randomisations, transfer experiments or breast-specific research screen.

## 7. Keep the run record private

**Fixed and adaptive research runs put a full local summary in `private/` and a rounded report in `share/`.** Demos retain the simpler layout in step 1. The robustness and shift results are entirely private. For verification, use the entire local output folder as described in [the receipt guide](RECEIPTS.md).

```sh
python -B -m genedock verify-run ../luad-report
```

| File or folder | Contents and handling |
| --- | --- |
| `share/index.html`, `share/summary.json`, `share/models.csv`, `share/comparisons.csv` | Rounded results for review. They omit endpoint text, counts, input checksums and individual records. Review the study context and disclosure risk before any release. |
| `share/run-code.txt` | A fresh random code also printed in the HTML and held in the receipt. Keep it with the reviewed report files to distinguish runs. |
| `private/index.html` | Local outcome description, counts and results for interpretation. Keep this summary private. |
| `private/receipt.json` | Project, method, software version, run code, endpoint and label definitions. Includes counts of eligible, mapped, mixed and paired people by class, site counts and pairs. Also records checksums for both input tables, the study definition, graph snapshot and verified graph content, the share files and any private metrics. |
| `private/metrics.json` | Adaptive runs only. Includes aggregate ranking points, higher-precision scores, support, selection counts, similarity summaries and comparison diagnostics. |

Match the HTML run code to the receipt before interpreting a report or comparing two runs. A fresh run can have the same rounded scores and a different code. The code links copies of a report. It is not a password or a guarantee of anonymity.

If permitted, release only reviewed files from `share/`. Keep the entire `private/` folder, source inputs, graph and any linkage keys local. Never distribute the whole research output folder by mistake. The exported files cannot explain a local endpoint on their own. Supply a separately reviewed, non-identifying description of the outcome and label direction when needed.
