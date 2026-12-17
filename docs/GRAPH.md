# Build the reference graph offline

The benchmark needs a verified reference graph. If you already have a trusted copy with the required content and its SHA-256, set `GENE_DOCK_GRAPH` to the absolute file path and `GENE_DOCK_GRAPH_SHA256` to the expected file digest. Otherwise, use the optional builder below.

**The four source files and the database are excluded.** Without the exact reference inputs you cannot regenerate this graph from the software alone. A synthetic test verifies the code path. A successful reconstruction also requires the real input checks and the graph content check to pass.

## Check readiness offline

Run `python -B -m genedock check-setup` to inspect the installed package versions and check any configured graph. Add `--reference ../reference` to compare each of the four original files against its pinned SHA-256. The command prints expected filenames and status, never local paths. It installs nothing and reads no study records. Review each line. A successful inventory command can report missing components. Supply a verified graph before a real analysis.

## Reference inputs

Obtain these four files under the applicable [provider terms and credits](../NOTICE.md#reference-graph). Place them together in an external directory, separate from any benchmark study files. Keep the compressed STRING files as supplied. Use the unchanged text and CSV files for the other two inputs.

| Provider and release | Required file |
| --- | --- |
| STRING consortium, human v12.5 | [9606.protein.aliases.v12.5.txt.gz](https://stringdb-downloads.org/download/protein.aliases.v12.5/9606.protein.aliases.v12.5.txt.gz) |
| STRING consortium, human v12.5 | [9606.protein.physical.links.v12.5.txt.gz](https://stringdb-downloads.org/download/protein.physical.links.v12.5/9606.protein.physical.links.v12.5.txt.gz) |
| [Reactome release 98](https://doi.org/10.5281/zenodo.24067822) | `Ensembl2Reactome.txt` |
| [Broad Institute DepMap Public 26Q1](https://depmap.org/portal/data_page/) | `CRISPRGeneEffect.csv` |

The [builder](../genedock/builder/__init__.py) checks each file against its expected SHA-256 before parsing. Changing line endings, decompressing and recompressing files or substituting a newer release can change the digest. The command makes no network requests.

## Create a local database

Install the [dependencies](../requirements.txt) first. Run the following in a POSIX shell from the repository root. This example uses a sibling directory named `reference` containing the four files. Choose an unused output filename in an existing directory outside the repository.

```sh
source_dir="$(cd ../reference && pwd)"
graph="$source_dir/graph.sqlite"
if digest=$(OPENBLAS_NUM_THREADS=4 python -B -m genedock.builder "$source_dir" "$graph")
then
    export GENE_DOCK_GRAPH="$graph"
    export GENE_DOCK_GRAPH_SHA256="$digest"
    printf '%s\n' "$digest"
fi
```

The command prints the SHA-256 of the newly written SQLite file. Retain it separately to verify that same copy in future runs. Existing files are never overwritten. Keep the database out of version control.

### Windows PowerShell example

With the same four verified files in an external folder, run the following from the extracted source directory in your study environment. Choose a new output file. Inspect the builder result before reusing the digest.

```powershell
$sourceDir = (Resolve-Path -LiteralPath ../reference).Path
$graph = Join-Path -Path $sourceDir -ChildPath graph.sqlite
$digest = python -B -m genedock.builder "$sourceDir" "$graph"
if ($LASTEXITCODE -ne 0 -or $digest -notmatch '^[0-9a-f]{64}$') {
    throw "Graph creation failed. Review the original files."
}
$env:GENE_DOCK_GRAPH = $graph
$env:GENE_DOCK_GRAPH_SHA256 = $digest
python -B -m genedock check-setup
```

When using an existing graph, set the two environment variables to the absolute snapshot path and its separately retained trusted SHA-256, respectively. You can then run the setup check without rebuilding.

## What the builder checks

1. Resolve STRING proteins with a single Ensembl gene identifier. Reject ambiguous symbol and Entrez assignments. Assign zero-based indices in ascending Ensembl ID order.
2. Keep physical links scoring at least 700 between distinct resolved genes. For each undirected pair, divide its highest score by 1,000. Physical association can include membership in the same complex.
3. Keep distinct human Reactome gene and pathway pairs for the retained genes. Strip numeric Ensembl version suffixes and check that pathway names agree.
4. Reconcile DepMap columns by symbol and Entrez ID, excluding conflicts and repeated gene columns. Keep variable columns with at least two observations and at least 80% coverage. Fill remaining gaps with the column mean. For each gene select up to 25 other genes by absolute Pearson correlation of at least 0.35. Break ties by ascending Ensembl ID. Retain a pair if either gene selects it, using the absolute correlation as its weight.

The builder checks SQLite integrity, foreign keys and the [content digest](../genedock/cohort.py) before writing. The digest covers the ordered identifiers, memberships and exact edge weights consumed by the benchmark. The output contains only `genes`, `gene_pathways` and `edges`. The file digest may vary with SQLite layout even when the content matches.

Different numerical libraries or processors can change the last digits of a correlation. If the content check fails, verify the dependency versions and numerical environment. Treat the reconstruction as unverified until that check passes.
