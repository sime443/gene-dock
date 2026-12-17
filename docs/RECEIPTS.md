# Verify a local study

After a run, keep the entire output folder together. Use the original folder or a byte-for-byte copy. Run the following from the Gene Dock checkout with CPython 3.12. These checks use only the standard library, read files locally and leave them unchanged.

| Method | What to open first | What stays private |
| --- | --- | --- |
| Fixed or adaptive research run | `private/index.html` | Everything under `private/`, including the receipt. Review the rounded files in `share/` separately before any release. |
| Selection diagnostics or site differences | `index.html` | The entire folder, including the receipt, site keys and site tables. |

The private summary shows the endpoint, label direction, who reached scoring and how the methods compare. Check the supported pair count first. If every pair used fallback, the fixed comparisons can still be read. There is no evidence on the selectors in that case. Follow the [local study guide](STUDIES.md) for interpreting a partial fallback.

## Check the outputs

Pass the run root even when it contains separate `private` and `share` folders.

```sh
python -B -m genedock verify-run ../luad-report
```

This checks the expected set of files, every recorded output digest, the run code, the receipt's counts and the release-specific layout. For V3.7 site diagnostics it also reconciles the site flow and the scored pairs using private site keys. You will see a reminder that the original study and graph were unchecked.

## Also check the sealed study and graph

For a research run, supply either optional argument or both. An explicit graph path is required for a file comparison. This check does not use the graph environment variables automatically.

```sh
python -B -m genedock verify-run ../luad-report --inputs ../luad-input --graph ../reference/graph.sqlite
```

- `--inputs` checks the original seal, the two study tables, the canonical outcome definition and the roster counts against the receipt. For a V3.7 MAF import it also checks the [private import record](MAF.md). It cannot verify the accuracy of the original labels or prove specimen coverage.
- `--graph` compares the exact file bytes with the snapshot digest recorded at analysis time. It does not repeat the graph content query or refit the models. See the [graph guide](GRAPH.md) for initial content verification.

The diagnostics demos have receipts and use fictional data. Omit both source arguments for those demos. Fixed and adaptive demos have no receipts. Use `python -B -m genedock verify --strict` for the frozen release itself. A [locked external validation](VALIDATION.md) uses its own binding records.

## If a check fails

Stop using the affected copy for comparison. Check for an incomplete copy, a spreadsheet that rewrote a CSV, an extra file, a renamed output or a source from a different run. Use regular files without symbolic or hard links. Keep original evidence intact. Recover an independently retained copy or rerun the sealed study to a fresh folder. Verification never silently rewrites a checksum.

## What the receipt records

V3.7 research outputs use receipt schema 2. The common fields include the method, software version, project, random run code, sealed input definition and digests, graph file and verified content digests, counts and outcomes at each stage, and a relative path to digest map for every output except the receipt. The `selection` field contains the support status and number of supported pairs for workflows with selectors. It is null for fixed comparisons. A schema 2 study definition is a separate concept and identifies an import with provenance.

The receipt checksum covers its canonical JSON fields except the checksum itself. The earlier split-folder digest fields and single-folder graph field remain available for local scripts. The verifier recognises older fixed and adaptive records from V3.4–3.6, robustness records from V3.5–3.6 and site records from V3.6. It labels these as legacy. They lack a receipt checksum, and older diagnostics recorded only the graph file digest.

These checks can identify inconsistent files or accidental replacement. Someone who can replace the complete folder can also replace its digests. Keep a separate, protected copy of the receipt if you need to compare it later. A run code links copies and offers no access control. Even pseudonymous sites can be recognised from small counts.
