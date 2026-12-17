# Research roadmap

V3.7.1 keeps the V3.7 models and benchmark results fixed. The research question remains open. When does information from a gene network improve ranking over exact genes alone? The available studies show inconsistent gains. Gene Dock has no established clinical use.

## Work you can start today

Choose one task. A precise account of where a check failed is useful, even if you cannot fix it. Use the [contribution guide](CONTRIBUTING.md) to report the outcome.

| Task | Start here | What to report |
| --- | --- | --- |
| Review the first visit | Open [DEMO.html](DEMO.html) offline from the extracted project. Try keyboard navigation and a narrow window. | Which step was hard to follow? Suggest a specific change and explain how to check it. |
| Rebuild the tables | Follow the [record audit](docs/AUDIT.md) through the `tables` command using CPython 3.12. | Whether all six regenerated files match [the originals](audit/results/). This checks reporting from saved numbers. |
| Test the site example | Run the [fictional site comparison](docs/SHIFT.md) on a clean installation. | Check for 160 profiles, eight sites and 766 pairs. Verify the run receipt. Report the first difference, if any. |
| Test a boundary | Start with [the validation tests](tests/test_validation_inference.py). | Use four fictional sites with zero gain at each. Check that the zero-width interval meets a positive width limit while the gain and positivity checks fail. |

## V3.8 priorities

These are proposed investigations. They have different standards of evidence.

1. **Can another team reproduce a full run?** Start in a clean environment. Follow the [reference graph guide](docs/GRAPH.md) using permitted copies of the exact four files. Verify the graph content, then repeat the [ovarian refit](docs/AUDIT.md) using the verified study files. Record which steps succeeded and where instructions or dependencies failed. A match establishes computational reproducibility on known data.
2. **Does the fixed model transfer?** An independent prostate evaluation is pending. Check the [eligibility requirements](docs/VALIDATION.md) for an unused, permitted cohort with documented separation from training, comparable outcomes and usable collection sites. The [PPCG review](docs/PPCG.md) lists unresolved questions about one candidate. If the requirements are unmet, record the gap and leave the cohort unscored.
3. **What would count as success?** Before examining target scores, specify the record rule, minimum worthwhile gain and precision requirement. Lock the protocol and bind the reviewed files. Evaluate the fixed blend against exact genes, report all five decision checks and retain inconclusive or negative results. Share findings only after a separate review of disclosure risk and permissions.

## Future methods

The [ovarian audit](docs/AUDIT.md) showed that choosing a different eligible record changed the size of the ranking deficit. Which findings persist under a rule chosen in advance? Propose a separate exploratory comparison with a fixed baseline, identical scored pairs and a check on site influence. Keep the original evaluations intact. A new result on previously inspected records needs an independent test before it can support a claim of generalisation.
