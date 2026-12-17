# Import a curated TCGA somatic MAF

Use `studies import-maf` for an **already annotated human somatic mutation table** from one project. This offline command reads local files. You select the specimens, verify sequencing coverage and assign the binary outcome before import. Gene Dock does no clinical record parsing, sequence analysis or automatic endpoint selection.

## Prepare the cohort

Define the outcome separately for each project. Document eligibility, time of assessment, missing or ambiguous outcomes, sequencing quality, and a rule for choosing one tumor specimen per person. Select specimens independently of the hits being tested. Use an independent assay or specimen manifest to confirm which samples were actually evaluated.

**A zero-hit profile can also mean missing data.** The importer preserves roster members even when the MAF contains no row for them. The V3.7 import record distinguishes an absent row from observed but excluded rows. A file alone cannot establish what the assay covered. Check coverage separately and resolve missingness before analysis.

Create an external UTF-8 CSV with this exact header and no other columns.

```csv
sample_id,project,site,label
```

| Field | Required value |
| --- | --- |
| `sample_id` | Exact TCGA tumor barcode in the MAF. A complete sample (15 characters), vial (16) or aliquot (28) is accepted. |
| `project` | The selected uppercase code, such as `LUAD`, without the `TCGA-` prefix. |
| `site` | Original two-character tissue source site from positions 6 and 7 of the barcode. Preserve leading zeros. |
| `label` | Exactly `1` for the positive class or `0` for the negative class. |

The first 12 barcode characters identify the participant. Repeated participants fail import, including multiple samples or aliquots. Accepted tumor type codes are `01` through `09` and `40`. Check the specimen's actual eligibility and project membership yourself. A barcode alone cannot establish either.

See the GDC [barcode hierarchy](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/) and [sample type codes](https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/sample-type-codes).

## Select the MAF rows

Use one consistent calling pipeline and release. Restrict the MAF externally to the selected samples. **Every row must match a full roster ID exactly**, including rows that will be excluded by classification. A sample-level ID cannot stand in for an aliquot ID. This prevents combining calls from different vials or including an unrelated sample by accident.

Supply a UTF-8 tab-delimited `.maf` or `.maf.gz` with at least one data row. Leading lines beginning with `#` are optional. The header must have unique, nonempty names including `Tumor_Sample_Barcode`, `Hugo_Symbol` and `Variant_Classification` in any order. Each row must have the same width. If present, `Mutation_Status` must be `Somatic` on every row. Other columns are ignored.

The following case-sensitive classifications count toward a gene hit.

| Group | Values |
| --- | --- |
| Substitution | `Missense_Mutation`, `Nonsense_Mutation`, `Nonstop_Mutation` |
| Splice or start site | `Splice_Site`, `Translation_Start_Site` |
| Frameshift | `Frame_Shift_Del`, `Frame_Shift_Ins` |
| In-frame change | `In_Frame_Del`, `In_Frame_Ins` |

The importer skips `Silent`, `Intron`, `IGR`, `RNA`, `lincRNA`, `Targeted_Region`, `Splice_Region`, `3'UTR`, `5'UTR`, `3'Flank`, `5'Flank`, `De_novo_Start_InFrame` and `De_novo_Start_OutOfFrame`. Unrecognized classifications stop import so that spelling or format changes cannot silently remove calls.

The importer skips the missing-symbol markers `Unknown`, `NA`, `N/A`, `None`, `Null`, `NaN`, `.`, `-` and `0` regardless of case. Remaining qualifying symbols must match `[A-Za-z0-9][A-Za-z0-9._-]{0,63}` and cannot contain `TCGA-` in any case. Blank symbols on qualifying rows fail validation. Gene case is preserved. Multiple qualifying rows with the same person and exact symbol give one hit. No alias lookup or symbol correction occurs during import.

See the GDC [MAF format](https://docs.gdc.cancer.gov/Data/File_Formats/MAF_Format/) and [TCGA classification vocabulary](https://docs.gdc.cancer.gov/Encyclopedia/pages/Mutation_Annotation_Format_TCGAv2/). The inclusion rules above are specific to this analysis.

## Import, review and seal

Keep both source files and the new study directory outside the checkout. Use ordinary local files without symbolic links or hard links. Start from the repository root and choose a destination that does not exist.

```sh
python -B -m genedock studies import-maf LUAD ../roster.csv ../selected.maf.gz ../luad-study
```

The V3.7 command creates four files. **Keep the entire directory private.** Deterministic numbering can be reversed with the original roster. Gene profiles, record counts and source hashes may also link to people or copies of the data.

| File | Contents |
| --- | --- |
| `participants.csv` | `person_id,project,site,label` for every roster member. Sorted sample IDs receive local IDs starting at `P000001`. Sorted sites receive codes starting at `S001`. |
| `hits.csv` | `person_id,gene` sorted by local ID and symbol. People with zero hits have no entry in this file. |
| `study.json` | Schema 2 template for the project and outcome. The importer fills in `import_sha256` and `import_counts`. |
| `import.json` | Local record of source and converted file hashes, observed rows and counts by participant and outcome group. It omits original sample IDs, paths and gene symbols. |

### Read the import record

The four person counts in `import_counts` sum to the roster size. The importer assigns each person the first applicable state in the table below. These counts describe the selected samples **before gene mapping**. They exclude anyone outside the supplied roster.

| State | Evidence in the supplied MAF |
| --- | --- |
| `retained` | At least one qualifying gene symbol survived the filters. Mapping to the graph remains a separate check. |
| `missing_symbol` | At least one row had an included classification and a recognised missing-symbol marker. No symbol survived. |
| `filtered_only` | Every observed row had an excluded classification. |
| `no_row` | The roster member had no row in this MAF. |

The private `records` section uses the same coded person IDs as the two tables. It counts excluded classifications first, then missing markers among qualifying rows, then retained rows. Each input row contributes to exactly one count. Multiple retained rows for the same person and gene contribute only one distinct hit. A malformed symbol on a qualifying row still stops the import. The `by_outcome` section counts people by state within each label.

All imports record `coverage` as `unknown`. Even a retained row supplies no guarantee about assay scope. Do not interpret `no_row` as a negative test. The counts never alter the scores or automatically remove people.

### Seal the reviewed import

Review both tables. In `study.json`, fill in `endpoint` with the outcome and assessment time, `positive` with the meaning of label 1 and `negative` with the meaning of label 0. Use 1–120 printable characters per field without leading or trailing spaces. The class descriptions must differ even when ignoring case. Omit identifying details. Leave the three blank checksum fields empty. Preserve the prefilled import fields, both CSVs and the import record exactly as generated. If a source or table needs correction, repeat the import in a new folder.

Sealing requires both classes and at least three sites. It verifies the private import record, including the converted table hashes, participant counts and outcome breakdown. It then records the two table checksums and a checksum of the definition including the import fields. Each later study read repeats these checks. Keep source release information and selection notes separately.

The source digests cover the exact bytes read, including gzip wrapping. To compare a source later, compute its SHA-256 locally and compare it with `roster_sha256` or `maf_sha256` in `import.json`. Subsequent study checks work without those source files. Checksums can detect changes relative to a trusted copy. Replacing every file and checksum could defeat that comparison.

Earlier sealed three-file studies remain readable. Their converted tables cannot recover missing row histories. Keep those histories marked unknown or reimport the original files in a new directory. For Python callers, `convert(..., include_definition=True)` creates the audited study used by the command. The legacy two-CSV mode is for table conversion alone.

```sh
python -B -m genedock studies seal LUAD ../luad-study
python -B -m genedock studies check LUAD ../luad-study
```

For graph mapping, fold checks and analysis, install the [dependencies](../requirements.txt) and configure the [reference graph](GRAPH.md). Choose a new report directory separate from the input files.

```sh
python -B -m genedock studies check LUAD ../luad-study --with-graph
python -B -m genedock studies run LUAD ../luad-study ../luad-report
```
