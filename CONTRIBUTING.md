# Contributing to Gene Dock

Try a [starter task](ROADMAP.md) or bring a reproducible problem. Documentation fixes and reports of failed attempts are welcome. The [offline demo](DEMO.html) and fictional tests work without any external research data.

## Choose a contribution

| What you found | Use this issue template | Include |
| --- | --- | --- |
| A command fails or a page is unclear | [Bug or usability report](.github/ISSUE_TEMPLATE/bug.md) | Smallest fictional example, expected behaviour and observed behaviour |
| You tried to reproduce a result | [Reproduction report](.github/ISSUE_TEMPLATE/replication.md) | Which checks you performed, where you stopped and whether the output matched |
| You want to change a method or add a feature | [Proposal](.github/ISSUE_TEMPLATE/proposal.md) | Question, comparison and a test that could show the change fails |

Use **New issue** to select a template when the tracker is enabled. The links above show the questions offline. For a small correction you can open a pull request directly.

**Keep public examples fictional.** Write examples from scratch. Do not upload records, predictions, databases, precise local results, site keys, receipts, import histories, split tables, plans or bindings. This includes screenshots, raw logs and file hashes from private runs. Omit names, local paths, credentials and access details. If a report would expose sensitive information, withhold the details and use a private reporting channel if available.

## Make and test a change

1. Follow the [installation steps](README.md#install-dependencies-and-run-tests). Use CPython 3.12 and the pinned packages. Keep the environment, external inputs and generated folders outside the checkout.
2. Keep the change focused. For code changes, add a synthetic test covering the behaviour and run the suite below from the project root. For documentation, follow the edited steps and open each changed link.
3. Review your staged changes and commit metadata before publishing. The repository ignores unrecognised paths by default. If a new source file is missing, check the ignore rules and allow only the intended path. Keep private directories excluded.
4. Complete the [pull request checklist](.github/pull_request_template.md). Include commands, outcomes and checks you could not run. Leave the release manifest for the release review.

```sh
python -B -m unittest discover -s tests
```

The optional live graph test requires a configured reference graph. For a short check after installation, choose an unused destination and run the fictional site example.

```sh
python -B -m genedock.shift demo OV ../demo-OV-shift
python -B -m genedock verify-run ../demo-OV-shift
```

## Check the parts you touched

- **Reports.** Try each interactive view. Match the question, numbers and conclusion. Distinguish fictional demonstrations from research results. Refresh the content security policy hashes for changed inline styles or scripts.
- **Studies.** Use the [project interface](docs/STUDIES.md) and synthetic command-line tests. Cover missing or filtered records, exclusions by outcome, tied largest sites and unsupported selection. Retain excluded sites in private summaries. Confirm that `verify-run` detects altered output.
- **Methods.** Define the comparator, population and metric. Separate exploration from a planned test. Keep held-out labels and clinical intake information out of model choice. Check ties, weak support, missing or constant site measures, unavailable comparisons and baseline fallback. Preserve the original denominators and frozen benchmark files. Evaluate new record rules in a separate [sensitivity analysis](docs/AUDIT.md).
- **Validation.** Preserve older protocol locks. Test both sides of numerical boundaries, all six-site permutations and binding with two independently sealed fictional targets.

## Release review

Review every tracked path, the aggregate outputs and the permitted distribution terms in [NOTICE.md](NOTICE.md). Preserve existing benchmark files byte for byte. Refresh `SHA256SUMS` from the reviewed files only. Sort by relative path, exclude the manifest itself and use one line per file with the lowercase SHA-256, two spaces and the relative path. Run `python -B -m genedock verify --strict` on a fresh copy of the finished release. This checks a distribution against its manifest. An edited working tree may differ until the next release.
