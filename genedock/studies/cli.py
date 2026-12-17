"""Commands for independent, locally curated TCGA project studies."""

import json
from pathlib import Path
import sqlite3

from .. import destination, check
from .catalog import CODES, profile
from .inputs import read_study, seal
from .workspace import initialize, write_new


def register(parser):
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("list", help="List the available project templates")
    for key, description in (
        ("show", "Review the selected project and design prompt"),
        ("init", "Create the external study template and two empty tables"),
        ("import-maf", "Import a selected roster and matching somatic MAF into a new template"),
        ("seal", "Validate and record the input and endpoint digests once"),
        ("check", "Verify the study definition and input tables without fitting"),
        ("demo", "Run the same fictitious test cohort locally for the selected profile"),
        ("run", "Fit a sealed study with separate private and share folders"),
    ):
        command = sub.add_parser(key, help=description)
        command.add_argument("code", metavar="CODE", help="TCGA abbreviation such as LUAD")
        if key == "import-maf":
            command.add_argument("roster", type=Path)
            command.add_argument("maf", type=Path)
        if key in ("seal", "check", "run"):
            command.add_argument("inputs", type=Path)
        if key in ("demo", "run"):
            command.add_argument("--adaptive", action="store_true",
                                 help="Compare 13 fixed models and two nested selection rules")
        if key == "check":
            command.add_argument("--with-graph", action="store_true",
                                 help="Verify mapping and forecast pair support before fitting")
            command.add_argument("--method", choices=("all", "fixed", "adaptive", "robustness", "shift"),
                                 default="all", help="With --with-graph, check one route or all (default)")
        if key in ("init", "import-maf", "demo", "run"):
            command.add_argument("destination", type=Path)


def _import(opts, code, out):
    from .maf import convert

    convert(code, opts.roster, opts.maf, out, include_definition=True)


def _execute(opts):
    action = opts.action
    if action == "list":
        for code in CODES:
            print(f'{code:5} {profile(code)["name"]}')
        return
    code = opts.code.upper()
    spec = profile(code)
    if action == "show":
        print(f'TCGA-{code}  |  {spec["name"]}\n{spec["review"]}\n{spec["source"]}')
        print("Exploratory template. Define one independent binary outcome locally.")
        return
    if hasattr(opts, "destination"):
        out = destination(opts.destination)
        check(not any(p.is_symlink() for p in opts.destination.absolute().parents),
              "Choose an output path without symbolic links.")
    if action in ("init", "import-maf"):
        if action == "init":
            initialize(code, out)
        else:
            _import(opts, code, out)
        print(f"{code} template created. {spec['review']}")
        if action == "import-maf":
            print("Complete only endpoint, positive and negative in study.json before sealing. "
                  "Keep all four files private. Preserve import.json, the import fields in study.json "
                  "and both converted tables. Verify specimen coverage independently.")
        else:
            print("Complete both tables and the three outcome fields in study.json before sealing.")
        return
    if action == "seal":
        seal(opts.inputs, code)
        print(f"{code} tables and outcome definition sealed. Keep this input folder private.")
        return

    if action == "demo":
        if opts.adaptive:
            from .adaptive import demo
            from .adaptive_report import render
        else:
            from .synthetic import demo
            from .reports import render
        write_new(out, render(demo(code)))
        print("Synthetic example only. Every project uses the same fictitious profiles.")
        print("Open index.html in the new demo folder.")
        return

    if action == "run":
        from ..adaptive.preflight import separate_roots
        separate_roots(opts.inputs, out)
    if action == "check":
        check(opts.with_graph or opts.method == "all", "Use --with-graph for a method-specific check.")
    people, hits, meta = read_study(opts.inputs, code)
    if action == "check" and "import_counts" in meta:
        print("Import record verified. Review import.json privately. Specimen coverage remains unknown.")
    if action == "check" and not opts.with_graph:
        print(f"{code} format and digests verified. Mapping and fold support remain unchecked.")
        return
    from ..cohort import graph
    from .analysis import prepare
    try:
        network = graph()
    except (OSError, sqlite3.Error, ValueError):
        raise ValueError("Reference graph unavailable or unverified. Check GENE_DOCK_GRAPH and "
                         "GENE_DOCK_GRAPH_SHA256 against docs/GRAPH.md. "
                         "The fictional demo works without an external graph.") from None
    study = prepare(people, hits, network)
    if action == "check":
        from .preflight import cohort_summary, describe, fixed_summary, forecast
        message = fixed_summary(study) if opts.method == "fixed" else describe(forecast(study), opts.method)
        print(f"{code} inputs, graph and outer folds verified. No model was fitted.")
        print("Keep these aggregate counts private.")
        print(cohort_summary(study, meta))
        print(message)
        return
    from .receipt import publish
    private = None
    if opts.adaptive:
        from .adaptive import evaluate
        from .adaptive_report import render
        from .preflight import forecast, warn
        projected = forecast(study)
        warn(projected)
        summary = evaluate(study, code, mode="research")
        check(projected["status"] == summary["status"] and
              all(projected[k] == v for k, v in summary["support"].items()),
              "Observed selection support differs from the preflight. No report was written.")
        private = {"metrics.json": json.dumps(summary, indent=2, allow_nan=False) + "\n"}
        method = "adaptive"
    else:
        from .analysis import evaluate
        from .reports import render
        summary = evaluate(study, code, mode="research")
        method = "fixed"
    publish(out, render(summary), meta, study, method, private_files=private)
    print(f"{code} complete. Open private/index.html for the full report. Keep all of private/ "
          "local. Review share/index.html and the share folder before releasing anything.")
    if opts.adaptive and summary["status"] != "supported":
        if summary["status"] == "fallback_only":
            print("Selection unavailable. All pairs used baseline fallback. Interpret fixed comparisons only.")
        else:
            print("Some pairs used baseline fallback. Check private/metrics.json before comparing selectors.")


def execute(opts):
    try:
        _execute(opts)
    except (OSError, sqlite3.Error, RuntimeError, UnicodeError):
        raise ValueError("Study file or database error. Check the documented paths and formats.") from None
    except ImportError:
        raise ValueError("Install the dependencies in requirements.txt for numerical analysis.") from None
