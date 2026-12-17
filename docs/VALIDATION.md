# Testing a fixed prostate model on an independent cohort

**Status in V3.7** — The scoring and input verification paths have passed synthetic checks. No previously unused prostate cohort has been scored. None of the published lung, pancreatic or internal prostate analyses establishes how the prostate model performs on new data.

**New plans use protocol 3.7.** The models, training population, outcome and five decision criteria are unchanged. The fixed design now records the resampling method and decision rule. Use the current template for a new lock.

**Plans locked in V3.4–V3.6 carry protocol 3.4.** Keep your existing plan, checksums and any binding intact. Complete any remaining steps before scoring. The software recognises a locked 3.4 plan and retains its prescribed 10,000 draws at every site count. It reports the earlier protocol and current decision rule separately. Canonical site ordering and exact comparisons can change a result at a decision boundary. Record this numerical change before examining any target scores. Keep any prior report unchanged. A new file check cannot make an examined cohort independent.

## What this comparison can establish

The question is whether giving half the rare-feature weight to the physical network improves ranking over using exact rare genes alone. The fixed four models use the original common-feature and count baseline, then add either nothing, exact rare genes, physical-network similarity, or an equal mix of the last two. No model, weight, frequency threshold or ridge penalty is selected on the external target.

The training set is the verified TCGA-PRAD study in [the V3.1 series](SERIES.md). The positive class is a sum of 8–10 and the negative class a sum of 4–7 for the recorded primary and secondary Gleason patterns. Require both original patterns, each 2–5. A grade group alone is insufficient for these rules. This retrospective ranking question has no established clinical use.

The [analysis code](../genedock/studies/validation.py) scores each target case under the source feature definitions. During fitting it masks all target labels. It calculates pairwise comparisons only within observed target collection sites. It requires three informative sites and at least ten distinct paired people per class. These are minimum computational checks. Precision depends on site count, site concentration, class balance and the question. A small set of sites can give unreliable intervals even if the software runs.

## What the feasibility screen found

We reviewed public study descriptions before considering any external prostate scores. The search was limited to plausible candidates and cannot rule out a suitably curated subset elsewhere.

| Candidate | Reason to withhold a validation claim |
| --- | --- |
| [PPCG eligibility review](PPCG.md) | The 961 primary tumours in the published analysis are a promising lead. Eligibility, grading fields, collection sites, overlap and permissions for the specific extract require confirmation. |
| [CPC-GENE 2017 combined collection](https://raw.githubusercontent.com/cBioPortal/datahub/master/public/prad_cpcg_2017/meta_study.txt) | The 477 samples include TCGA-PRAD. Using the full collection could reintroduce training cases. A separate subset would require documented exclusions, eligibility, pathology and site checks. See also [the dataset review](https://pmc.ncbi.nlm.nih.gov/articles/PMC6511704/). |
| [German early-onset study](https://ega-archive.org/studies/EGAS00001003373) | The study description identifies one tissue collection centre. The separate sequencing laboratories cannot supply independent collection sites for this design. |
| [CPC-GENE controlled dataset](https://www.ega-archive.org/datasets/EGAD00001003706) | The archive describes an access process. Public catalogue information alone does not establish permissions, independent membership or usable grading and site variables. |

The next step is a documented cohort with no TCGA overlap, comparable primary untreated disease, adequate broad somatic coverage, two recorded grading patterns and reliable collection sites. Do not treat missing site codes as distinct centres. A pooled comparison would answer a different question and needs a separate design.

## Try a rehearsal

Run from the root with CPython 3.12 and the [numerical dependencies](../requirements.txt). Each output directory must be new and outside the source tree.

```sh
python -B -m genedock.validation demo ../prostate-demo
```

The demo splits an invented example into 120 source profiles and 40 target profiles with four synthetic target sites. It uses a gain of 0.01 and maximum interval width of 0.04 solely to demonstrate the checks. These illustrative numbers have no role in the real protocol. The demo never reports a real study decision.

## Prepare a real study

1. Create the plan before examining target scores. The output is a private folder containing a protocol template.

   ```sh
   python -B -m genedock.validation init ../prostate-plan
   ```

2. Complete the editable fields in `protocol.json`. Describe the cohort version and how overlap was checked, without participant identifiers. Set each verification flag only after checking it. Set a positive minimum worthwhile change in AUROC and the maximum acceptable **full width** of the 95% interval. Determine both from the research purpose and a precision analysis before opening the results. No thresholds are silently supplied. Use JSON numbers such as 0.01. The shortest decimal form of the parsed number must equal the supplied decimal value. A new plan containing a threshold that would silently change on conversion fails before locking.

3. Lock the completed protocol and retain a separate copy of it and its checksum. The lock detects changes relative to that checksum. It cannot prove chronology, blinding or independent membership. Record the plan with an independent reviewer or registry when appropriate.

   ```sh
   python -B -m genedock.validation lock ../prostate-plan
   ```

4. Prepare a separate PRAD target using [the local study instructions](STUDIES.md). Use the same binary outcome direction as the source. Record the exact strings below in the unsealed target definition. Use a normal hyphen in the numeric ranges. Exclude records that cannot be classified under the agreed rule.

   | Field | Value |
   | --- | --- |
   | endpoint | Gleason pattern sum |
   | positive | 8-10 |
   | negative | 4-7 |

   ```sh
   python -B -m genedock studies seal PRAD ../prostate-target
   python -B -m genedock studies check PRAD ../prostate-target
   ```

   The general local fitting command trains within a cohort. Running it on a reserved target can compromise the independence of a later comparison. Use only the format check above before the planned transfer. The analyst must verify the external source and any entity linkage separately. Coded local participant keys cannot certify independence from TCGA.

5. Configure the [verified reference graph](GRAPH.md). Use an existing series directory containing the four TCGA-PRAD objects, or the full verified TCGA snapshot described in [SERIES.md](SERIES.md). Bind the reviewed data to the locked plan before scoring.

   ```sh
   python -B -m genedock.validation bind ../prostate-plan ../tcga-series ../prostate-target
   ```

   This reads and verifies the inputs without fitting a model. It creates `binding.json` and `binding.sha256` in the private plan folder. The record covers the locked protocol, both sealed target tables, the definition and exact `study.json` bytes, the four training files, the training catalogue and the graph file. For a schema 2 import, the binding also records the digest of the private `import.json` ledger. Keep the ledger alongside the sealed inputs. Keep a separate copy of all four plan files outside that folder. The command refuses to overwrite an existing binding.

6. Score the bound inputs. Choose a new private results folder outside all three input folders.

   ```sh
   python -B -m genedock.validation run ../prostate-plan ../tcga-series ../prostate-target ../prostate-results
   ```

The run checks the binding again against the loaded data before fitting. A byte-identical copy in a new location is acceptable. A different target with the same outcome labels and a valid seal is rejected. If verification fails, compare against the separately retained records and restore the approved inputs. If a genuine study change is needed, preserve the old records and document a new plan. Local checksums detect accidental substitutions. Anyone able to replace every record can also replace its checksums. They establish neither the date of review nor the independence of the cohort.

Open the local HTML and retain the machine-readable private results. Neither file is intended for automatic public release. The command writes no individual predictions, identities or site rows. The private JSON includes aggregate counts, the plan and binding digests and input provenance. Keep all versions of a study together. Repeating a study after tuning on its results is exploratory.

## How to interpret the decision

The primary estimate is AUROC of the fixed blend minus AUROC of exact genes, using all opposite-label within-site pairs. The result records five checks.

- The observed gain reaches the declared minimum.
- The lower limit of the 95% interval exceeds zero.
- The interval width does not exceed the declared maximum.
- The mean change across equally weighted sites is positive.
- The change remains positive after omitting each informative scoring site in turn.

The tool also reports comparisons with the baseline and physical layer alone. Omission of one scoring site leaves the source fit unchanged. These checks cannot establish a clinical threshold or update a default. A lower limit above zero does not imply that the whole interval exceeds the declared minimum. Inspect every criterion and report negative or inconclusive findings as well.

## How V3.7 calculates the decision

Each bootstrap draw samples as many sites as there are informative target sites, with replacement, giving each site an equal chance. Within a draw, the difference in AUROC is the resampled net ranking points divided by the resampled pair count. Comparisons share the same draws and hold predictions fixed. No fitting or model selection occurs during resampling.

| Plan | Informative target sites | Calculation |
| --- | --- | --- |
| 3.7 | Three through six | Enumerate every ordered resample, combining identical count vectors with their exact multiplicities. Six sites give 46,656 ordered resamples. |
| 3.7 | Seven or more | Simulate 10,000 draws with the release generator and seed [638042, 10]. |
| Locked 3.4 | Three or more | Retain the stipulated 10,000 simulated draws with the same generator. |

Site contributions are ordered by pair count, then signed net points for the primary, physical and baseline comparisons, in that order. Tied contributions are interchangeable. Renaming a site leaves the summary unchanged when predictions and group membership stay fixed. The 2.5th and 97.5th percentiles use linear interpolation between ordered draws at positions (draw count − 1) × probability, counting from zero. Enumeration removes Monte Carlo variation. It cannot create additional evidence from a small number of sites.

**Precision.** All ranking totals are in half-point increments. The primary AUROC difference, percentile endpoints and width are calculated as exact fractions. The private JSON records them as fraction strings under `results.resampling`. Gain and width are compared with the decimal thresholds inclusively, without an added tolerance. An interval from 0.03 to 0.07 therefore meets a 0.04 limit. The three checks requiring a positive value still reject zero. The rounded numbers in the HTML are for display.

**Simulation warning.** For simulated draws only, V3.7 checks how the verdict would respond if either percentile rank moved by up to 32 places, approximately twice the binomial standard deviation of the nominal rank in 10,000 draws. It compares the most and least favourable endpoints and widths. The report flags a borderline simulation whenever this changes whether the lower limit exceeds zero or the width meets the cap. The private JSON includes the ranges under `results.resampling.rank_sensitivity` and the flags under `simulation_warning`. This sensitivity check leaves the original five criteria intact. It gives no second confidence level or guarantee of precision. Interpret a flagged decision cautiously and avoid changing a threshold after looking at a result.

For background on external model evaluation, see [Riley et al., BMJ 2024](https://www.bmj.com/content/384/bmj-2023-074820). This software evaluates discrimination for a research endpoint. It supplies neither calibrated individual risks nor an assessment of clinical benefit.
