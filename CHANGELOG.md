# Gene Dock release history

[Start here](README.md) · [Research roadmap](ROADMAP.md) · [Original breast benchmark](docs/BREAST.md)

## V3.7.1 | First run and public contributions

- Added a [five-minute walkthrough](DEMO.html) using the existing fictional eight-site example. A sensitivity check shows how holding out a site's results changes the total with predictions fixed.
- Shortened the introduction, moved earlier findings here and mapped the [workflow](docs/ARCHITECTURE.md). Added links from the offline command guide.
- Added a [research roadmap](ROADMAP.md), three issue templates, a pull request checklist and [automated checks](docs/CI.md) for changes and releases.
- Checked the walkthrough against fresh synthetic scores and separated file verification from a symbolic link test on systems without link privileges.
- Reviewed the release inventory, attribution and public examples. The scientific implementation, model choices, input definitions, previous example outputs and seven sets of benchmark files are unchanged. Protocols, receipts and the ovarian audit still carry V3.7 or their original study version.

Commands below run from the current project root. Use a different output directory if one already exists.

## V3.7 | Record selection and reproducible decisions

The [record audit](docs/AUDIT.md) follows 578 classifiable ovarian cases to 368 people contributing 2,308 scored pairs. Of 177 people without a usable match, 164 had no participant match in the supplied mutation identifiers, 12 had blank tumour barcode, gene and effect fields and one had a different specimen type only. The files cannot establish why records were absent.

Among the 401 matched people, 55 had two eligible tumour records. Choosing the other record throughout and rerunning selection changed the Adaptive deficit against the four-choice Reference selector from 73 to 146 points on the same pairs. Both selectors changed decisions. This sensitivity check cannot determine which record is preferable. The earlier benchmark tables, the four-model default and the original models remain unchanged.

### Run a quick check

From the extracted folder use the commands below. The first reports setup status, the second checks the release, and the third regenerates the audit from its saved aggregate numbers. Choose a new output folder.

    python -B -m genedock check-setup
    python -B -m genedock verify --strict
    python -B -m genedock.audit tables ../record-audit

Read the [audit guide](docs/AUDIT.md) for the full numerical replay. For a fictional local example after installing dependencies, try the following commands.

    python -B -m genedock.shift demo OV ../demo-OV-shift
    python -B -m genedock verify-run ../demo-OV-shift

### What changes for local research

- The [MAF importer](docs/MAF.md) keeps a private record of absent, filtered, unusable and retained observations. A missing row alone cannot establish assay coverage.
- The [pre-fit check](docs/STUDIES.md) counts how many pairs support the requested method. No supported pairs means the selector comparison is unavailable. Fixed-model results can still be examined.
- Private reports show counts by outcome, absolute scores and differences. Local site tables retain excluded groups and use common private keys. When several sites tie for largest, the report shows their range.
- For fixed and adaptive studies, start with the new private summary. Keep it local. For robustness and site comparisons, keep the entire folder private. The [run verifier](docs/RECEIPTS.md) can also check the sealed inputs and reference file.
- New local intervals use all ordered site resamples up to six informative sites and 10,000 reproducible draws above six. The [separate prostate protocol](docs/VALIDATION.md) defines the numerical decision checks, including the handling of older locked plans. No independent prostate validation result is available.

## V3.6 | Why rankings change between sites

[Open the site comparison report](shift/results/index.html) to explore four model comparisons, nine measures of how studies differ, and the availability of mutation records before scoring. The diagnostic checks use the same 13 candidates, four selection rules and eight evaluations as V3.5. The default workflow is unchanged.

| Finding | What it tells us |
| --- | --- |
| Ovary | Of 578 people with a usable outcome, 177 had no usable mutation-record match. Only 10 of 2,308 scored pairs fell outside the highest rare-gene overlap group. That grouping alone cannot explain the ranking gap between the largest site and the others. |
| Colon | One site contributed 4,840 of 6,606 pairs. Adaptive tied baseline there and lost 14 points across the remaining sites. |
| Prostate | The fixed blend improved on exact genes when weighting by pairs but lost ground with equal weight per site. An independent test remains outstanding. |

The results are descriptive. Counts of mapped genes do not establish sequencing depth. Missing records and differences in case mix cannot by themselves establish causes.

After [installing the dependencies](README.md#install-dependencies-and-run-tests), try the fictional example.

    python -B -m genedock.shift demo OV ../demo-OV-shift

Open ../demo-OV-shift/index.html. The [site analysis guide](docs/SHIFT.md) explains each measurement, how to run your own study and how to rebuild the eight analyses. Keep all local site reports private.

## V3.5 | Model selection and robustness

**[Explore the V3.5 report](robustness/results/index.html)** or try the [worked example](docs/ROBUSTNESS.md). Two rules test how much a model choice depends on individual training sites. Guarded can revert to the baseline. Restricted can revert to the four-choice Reference selector. Both use the same 13 candidates as before. The default four-model analysis is unchanged.

| Analysis | Guarded vs Adaptive | Restricted vs Adaptive | Restricted vs Reference |
| --- | ---: | ---: | ---: |
| Lung | −16 | 0 | 0 |
| Colon | −3 | +2 | −5 |
| Prostate | −28 | −14 | 0 |
| Ovary | +6 | +73 | 0 |
| Pancreas | Unsupported | Unsupported | Unsupported |
| Colon to rectum | 0 | +22 | 0 |
| CPTAC-3 lung | 0 | 0 | 0 |
| CPTAC-3 pancreas | −42 | 0 | 0 |

Values are changes in ranking points on matched pairs. Pair counts and endpoints vary, so do not add the rows. Neither new rule beat Reference on pair-weighted AUROC in any supported analysis. The ovarian recovery still left Restricted below baseline. These comparisons reuse previously examined data and remain exploratory.

After [installing the dependencies](README.md#install-dependencies-and-run-tests), try a fictional study from the extracted folder.

    python -B -m genedock.robustness demo COAD ../colon-demo

Open ../colon-demo/index.html. See [how to interpret the results](docs/ROBUSTNESS.md) and [run your own study](docs/STUDIES.md). Real robustness runs include private site-level diagnostics. Keep their entire output local.

**Separate prostate validation.** A new binding step associates the locked plan with the reviewed files before fitting. See the [migration and commands](docs/VALIDATION.md) and the [PPCG feasibility review](docs/PPCG.md). No independent prostate result is available. Gene Dock is research software and has no established clinical use.

## V3.4 | Independent local analyses

The default local study still compares four fixed models. Add `--adaptive` to compare all 13 candidates and both nested selection rules on the same held-out sites. The command uses your own cohort and does not check its results against a published score. The frozen reproduction commands remain separate.

After [installing the dependencies](README.md#install-dependencies-and-run-tests), use fresh folders outside this checkout.

```sh
python -B -m genedock studies demo PRAD ../demo-fixed
python -B -m genedock studies demo PRAD ../demo-adaptive --adaptive
python -B -m genedock.validation demo ../demo-transfer
```

Open the generated `index.html` in each directory. The examples use fictional data. The fixed and adaptive demos group the profiles into five and eight sites respectively, so their scores cannot be compared as measures of performance. The transfer rehearsal uses separate fictional source and target subsets.

| Example | Question it answers |
| --- | --- |
| `demo-fixed` | How do the anchor, direct, graph and diagonal models rank the same pairs? |
| `demo-adaptive` | What happens when a selector can choose among 13 candidates instead of four? |
| `demo-transfer` | How does a fixed 50/50 blend of exact genes and physical network compare with exact genes on separate fictional data? |

**Rebuild a published report.** Use `python -B -m genedock.adaptive tables ../adaptive-tables` for the V3.3 comparisons with V3.4 reporting. The shorter `python -B -m genedock tables ../breast-tables` rebuilds the original breast benchmark. Both read saved aggregates. For a full model refit with the original data, follow the [reproduction guide](docs/ADAPTIVE.md).

**Change to local output paths.** For a sealed study, read `share/index.html` and match its run code to `private/receipt.json`. Adaptive studies also produce `private/metrics.json`. Keep the entire private directory local. Review the rounded results before sharing. A random run code links files from the same run. It does not anonymise the data.

**Research status.** This version corrects chart interpretations, checks inputs earlier and adds local tools. All numerical V3.3 results are unchanged. The four-model prostate transfer workflow has been rehearsed on synthetic data. No independent prostate performance estimate is available. The software evaluates retrospective ranking and has no established use for clinical decisions.

## V3.3 | Can we tell when a network will help?

**[Open the offline report](adaptive/results/index.html)** after extracting the project. Choose a comparison, inspect the study totals and expand the fixed-model tables. The report needs no installation. [Methods and commands](docs/ADAPTIVE.md) explain how to reproduce the analysis.

Gene Dock V3.3 lets each study choose among 13 recipes on training sites. It checks whether weak similarities dilute useful information, whether retaining exact gene identities helps, and whether the real network beats 19 degree-preserving controls. It also tests TCGA-trained models on two separate CPTAC-3 datasets. These are retrospective research comparisons of recorded pathology categories.

| Evaluation | Adaptive vs reference AUROC | Interpretation |
| --- | ---: | --- |
| Lung | 0.00000 | Both policies chose the same models on scored pairs |
| Colon | −0.00106 | The direction reverses with equal site weights |
| Prostate | +0.00425 | 14 net points gained, interval reaches zero |
| Ovary | −0.03163 | 73 net points lost |
| Pancreas | Unavailable | All 320 pairs used the baseline fallback |
| Colon → rectum | −0.01824 | 22 net points lost on transfer |

The reference can choose among four recipes without network propagation. The adaptive selector can choose any of those four plus nine network variants. **The wider choice did not reliably improve ranking.** Both selectors chose the baseline for external lung data and exact genes for external pancreatic data. A fixed network did better than baseline in the external pancreatic test, but that interval included zero. Neither selector chose that network.

The local four-model analysis remains the default. Adaptive selection is optional. Start with [scores](adaptive/results/scores.csv), [paired differences](adaptive/results/comparisons.csv), [network controls](adaptive/results/networks.csv) and [external counts](adaptive/results/external.csv).

## V3.2 | What changed the rankings?

**[Open the V3.2 investigation](diagnostics/results/index.html)** after extracting the project. Choose a study and follow its score from the baseline through pathway similarity to network propagation. The report runs offline without installation. [Methods and commands](docs/DIAGNOSTICS.md) explain all 19 model and scoring variants.

V3.1 compared a direct blend of exact genes and pathways with a network model. V3.2 separates the changes. Each study uses the same people, outcomes, split rules and evaluation pairs as before. The entries below are changes in ranking points. One correctly ranked pair earns one point.

| Study | Add rare pathways to baseline | Propagate instead of using raw pathways | Total change relative to baseline | Possible points |
| --- | ---: | ---: | ---: | ---: |
| Lung | −5 | +31 | +26 | 3,379 |
| Colon | +53 | +6 | +59 | 6,606 |
| Prostate | −5 | +8 | +3 | 3,295 |
| Ovary | −97 | −27 | −124 | 2,308 |
| Pancreas | −21 | +1 | −20 | 320 |
| Colon → rectum | −30 | −24 | −54 | 1,206 |

For the pancreatic group the loss was already present with pathways alone. For ovarian cancer and transfer to rectal cancer, both steps lost points. Giving sites equal weight reversed the change from propagation in ovarian and pancreatic cancer. All four complete site-refit intervals for propagation included zero. V3.3 adds separate lung and pancreatic tests. Prospective validation remains outstanding.

These are post hoc research diagnostics on the V3.1 data. They establish no clinical use and no universal winner. The existing breast and five-cancer results remain unchanged. See [scores](diagnostics/results/models.csv), [differences](diagnostics/results/differences.csv), [site refits](diagnostics/results/refits.csv), [coverage](diagnostics/results/coverage.csv) and [reassignment checks](diagnostics/results/shuffle.csv).

## Original V3.1 comparison

Read the [five-cancer report](series/results/index.html) or the [selection and reproduction guide](docs/SERIES.md).

| Study | Eligible cases | Baseline AUROC | Direct | Graph |
| --- | ---: | ---: | ---: | ---: |
| Lung adenocarcinoma | 492 | 0.5161 | 0.5200 | 0.5238 |
| Colon adenocarcinoma | 426 | 0.5836 | 0.5887 | 0.5925 |
| Prostate adenocarcinoma | 488 | 0.7238 | 0.7299 | 0.7247 |
| Serous ovarian cancer | 401 | 0.5550 | 0.5316 | 0.5013 |
| Pancreatic ductal subset | 138 | 0.5563 | 0.5313 | 0.4938 |
| Rectal cancer, trained on colon | 149 | 0.6153 | 0.5904 | 0.5705 |

The first five rows use held-out tissue source sites. The last row uses a separate project for testing. The rectal project alone had insufficient training support. Only mixed profiles at sites with both labels contribute evaluation pairs. [Selection counts](series/results/flow.csv), [model scores](series/results/models.csv) and [paired differences](series/results/comparisons.csv) accompany the report.

**There was no consistent improvement.** Direct features gave small pair-weighted gains in lung, colon and prostate cancer. All three differences changed sign with equal site weights. Graph features performed worse than the baseline in ovarian and pancreatic cancer and on the separate rectal test. The endpoints differ by study. These retrospective analyses establish no clinical use, treatment recommendation or independent validation of the breast benchmark.

| Goal | Where to start |
| --- | --- |
| Reproduce the research series | [Design](series/design.json), [source checksums](series/inputs.json) and [commands](docs/SERIES.md) |
| Read the original breast cancer benchmark | Open [the frozen results](results/index.html) after extraction. |
| Explore another cancer | Choose one of the [33 profiles](studies/README.md) and follow the [study guide](docs/STUDIES.md). |
| Bring your own data | Supply two curated tables or use the [somatic MAF importer](docs/MAF.md). |
| Verify all distributed files | Run `python -B -m genedock verify --strict` from a clean checkout using CPython 3.12. |
