# Automated checks

The [GitHub Actions workflow](../.github/workflows/checks.yml) runs on Ubuntu with CPython 3.12. It uses the pinned numerical packages, the published aggregate results and fictional data. Leave every personal or research file outside the repository. The workflow has read-only access to repository contents, requests no project secrets and uploads no study files or reports.

| Event | Checks |
| --- | --- |
| Branch push or pull request | Run the test suite, rebuild the ovarian audit from its aggregates, compare every regenerated file and verify the fictional study receipt. |
| Tag push or manual run | Also verify the complete release against `SHA256SUMS` before running the same checks. |

The optional external graph test skips when the graph is absent. A successful run demonstrates software behaviour with the included data. A fresh model fit needs the [external inputs](GRAPH.md) and separate study checks.

## Run locally

Use a fresh environment with the [dependencies](../requirements.txt) installed. Run these commands from the project root with two unused output paths outside the checkout. The comparison command uses a POSIX shell.

```sh
python -B -m unittest discover -s tests
python -B -m genedock.audit tables ../check-audit
diff -r audit/results ../check-audit
python -B -m genedock.shift demo OV ../check-demo
python -B -m genedock verify-run ../check-demo
```

The comparison prints nothing when the files match. A successful last step confirms the fictional run against its receipt. If a check fails, review the first failure and reproduce it locally. Keep private paths, source records and run folders out of issue reports.

## Preparing a release

Leave the release manifest alone in ordinary pull requests. Maintainers review the exact distribution files, update the manifest as described in [Contributing](../CONTRIBUTING.md), then run `python -B -m genedock verify --strict` from a clean copy. Run the workflow manually on the reviewed revision before tagging it. A failed tag check requires investigation before distribution. The workflow does not publish a release automatically.
