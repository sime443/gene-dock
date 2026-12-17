# Can the Pan Prostate Cancer Group provide an independent test?

**V3.5 decision — keep PPCG on the shortlist.** Gene Dock has no external prostate score. This review used public study descriptions and access terms only. No participant records were obtained, no access request was submitted and no PPCG model was fitted or scored.

## What the evidence supports

A [PPCG study of primary prostate tumours](https://doi.org/10.1038/s41467-026-77900-7) analysed whole genomes from 961 donors in six countries. Most had received no prior treatment. The paper describes Gleason grade groups and treats TCGA as a separate comparison cohort. The number 961 describes the published analysis. The number eligible under [Gene Dock's fixed protocol](VALIDATION.md) remains unknown.

The [consortium access page](https://panprostate.org/data.html) lists baseline clinical data and somatic variants separately from full clinical data. Full clinical access requires an application. The [study's data availability statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC13675244/) describes the approval process for controlled data. The consortium requires local ethics approval or an explicit waiver, restricts use to research and prohibits re-identification.

## Evidence needed before scoring

| Question | Evidence required for this comparison |
| --- | --- |
| Which records qualify? | A release-specific description of primary untreated tumours, one eligible record per donor, and comparable coverage of the somatic changes used by the source model. |
| Is the outcome the same? | Both recorded Gleason patterns for the relevant specimen, each in the range 2–5. A grade group alone cannot establish the two original values. |
| Are sites comparable? | Collection-centre codes for eligible records. Countries and sequencing laboratories cannot substitute for collection centres. At least three centres must contribute pairs, with at least ten distinct paired people per class overall. These are software minimums. Precision still needs assessment. |
| Is the target independent? | Documented cohort provenance or confirmation from the data custodian that the selected release excludes TCGA-PRAD training participants. Separate analyses in a paper do not guarantee this for a particular extract. Do not attempt to identify donors. |
| Is the use covered? | Documented permission for the planned analysis and reporting, including the exact release, access date, applicable ethics review and publication terms. |

**Next decision.** Check the release-specific field dictionary and aggregate eligibility counts before requesting a larger dataset. If the baseline release lacks essential fields, confirm whether the full clinical release supplies them. Keep the target unscored until these checks are complete. Binding a study plan to files detects changes to those files. It cannot establish cohort independence or reconstruct missing clinical information.
