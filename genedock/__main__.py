"""Gene Dock research benchmarks and independent cancer studies."""

import argparse
import os
from pathlib import Path
import re

from . import ROOT, check, destination, input_guard, load, sha, sources
from .reporting import project, require_size
from .tables import render


def inventory(root, paths):
    """Check every release path, excluding only the root Git administrative directory."""
    expected = set(paths) | {"SHA256SUMS"}
    dirs = {p.as_posix() for name in expected for p in Path(name).parents if p != Path(".")}
    found = set()

    def visit(folder):
        for child in folder.iterdir():
            name = child.relative_to(root).as_posix()
            check(not child.is_symlink(), "Linked path in distribution")
            if name == ".git" and child.is_dir():
                continue
            if child.is_dir():
                check(name in dirs, "Unexpected directory in distribution")
                visit(child)
            else:
                check(child.is_file() and child.stat().st_nlink == 1, "Unexpected file type")
                found.add(name)

    visit(root)
    check(found == expected, "Unexpected or missing release files")


def verify(strict=False):
    from .studies.catalog import validate_catalog
    paths = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        p = ROOT / name
        check(re.fullmatch("[0-9a-f]{64}", digest) and name not in paths and
              p.resolve().is_relative_to(ROOT) and not p.is_symlink() and p.is_file() and
              sha(p) == digest, "Manifest verification failed")
        paths.add(name)
    check("inputs.json" in paths, "Missing input catalog")
    if strict:
        inventory(ROOT, paths)
    validate_catalog()
    sources()
    results = ROOT / "results"
    rendered = render(load(results / "summary.json"))
    check({p.name for p in results.iterdir()} == set(rendered), "Unexpected result set")
    for name, value in rendered.items():
        check("results/" + name in paths and (results / name).read_bytes() == value.encode("utf-8"),
              "Results do not match the summary")
    from .shift.results import verify as verify_shift
    from .audit.results import verify as verify_audit
    count = verify_shift()
    audit_count = verify_audit()
    print(f"Verified {len(paths)} listed files, {len(rendered)} breast benchmark files, "
          f"five series files, seven diagnostic files, ten adaptive files, seven robustness files, {count} site comparison files and {audit_count} record audit files.")


def export(result, path):
    target = destination(path)
    rendered = render(result)
    target.mkdir(mode=0o700, parents=True)
    for name, text in rendered.items():
        with (target / name).open("xb") as stream:
            stream.write(text.encode("utf-8"))


def fetch(path):
    """Explicit opt-in download of the four cataloged files only."""
    from urllib.request import HTTPRedirectHandler, build_opener

    class NoRedirect(HTTPRedirectHandler):
        def redirect_request(self, *args):
            return None

    target = destination(path)
    target.mkdir(mode=0o700, parents=True)
    client = build_opener(NoRedirect())
    for name, meta in sources().items():
        with client.open(meta["url"], timeout=60) as response:
            body = response.read(meta["bytes"] + 1)
        check(len(body) == meta["bytes"], "Unexpected input length")
        with (target / name).open("xb") as stream:
            stream.write(body)
        check(sha(target / name) == meta["sha256"], "Input digest mismatch")
    input_guard(target)
    print("Four study files verified.")


def analyse(folder):
    from threadpoolctl import threadpool_limits
    from .benchmark import baseline, sensitivity
    from .controls import controls
    from .counts import run
    from .engine import Study
    from .refits import delete

    with threadpool_limits(limits=1):
        study = Study(folder).prepare()
        check(len(study.sites) == 35, "Unexpected training sites")
        base, maps, hits, parts, _ = baseline(study)
        require_size(base["mixed"])
        return project({
            "benchmark": base,
            "deletions": delete(study, base["mixed"]),
            "sensitivity": sensitivity(study, maps),
            "controls": controls(study, maps[10], hits, parts),
            "count_review": run(study, base),
        })


def main():
    os.umask(0o077)
    args = argparse.ArgumentParser(
        description=__doc__, prog="python -m genedock",
        epilog="Start with START.html. For the ovarian record audit use python -m genedock.audit. For site differences use python -m genedock.shift. For selection diagnostics use python -m genedock.robustness. For frozen network comparisons use python -m "
               "genedock.adaptive. For the separate prostate study use python -m "
               "genedock.validation. For a local example use studies demo PRAD OUT --adaptive.")
    commands = args.add_subparsers(dest="command", required=True)
    from .studies.cli import register, execute
    register(commands.add_parser("studies", help="Open the multi-project research tools"))
    readiness = commands.add_parser("check-setup", help="Check the Python setup and reference graph offline")
    readiness.add_argument("--reference", type=Path, help="Also verify all four graph source files")
    run_check = commands.add_parser("verify-run", help="Check a private local result against its receipt")
    run_check.add_argument("folder", type=Path, help="Complete run folder outside this checkout")
    run_check.add_argument("--inputs", type=Path, help="Also check the original sealed study")
    run_check.add_argument("--graph", type=Path, help="Also check the original graph snapshot")
    verify_cmd = commands.add_parser("verify", help="Check manifest and all seven sets of research results")
    verify_cmd.add_argument("--strict", action="store_true",
                            help="Reject files outside the distribution inventory")
    for k, help_text in (("tables", "Rebuild only the frozen breast benchmark tables"),
                         ("fetch", "Download and verify the breast benchmark inputs"),
                         ("all", "Recompute the frozen breast benchmark using external data")):
        sub = commands.add_parser(k, help=help_text)
        if k == "all":
            sub.add_argument("inputs", type=Path)
        sub.add_argument("destination", type=Path)
    opts = args.parse_args()
    try:
        if opts.command == "studies":
            execute(opts)
        elif opts.command == "check-setup":
            from .readiness import inspect
            print("\n".join(inspect(opts.reference)))
        elif opts.command == "verify-run":
            from .studies.receipt import verify_run
            print(verify_run(opts.folder, inputs=opts.inputs, graph=opts.graph))
        elif opts.command == "verify":
            verify(opts.strict)
        elif opts.command == "fetch":
            fetch(opts.destination)
        else:
            target = destination(opts.destination)
            if opts.command == "all":
                from .adaptive.preflight import separate_roots
                separate_roots(opts.inputs, target)
            reference = load(ROOT / "results" / "summary.json")
            result = reference if opts.command == "tables" else analyse(opts.inputs)
            export(result, target)
            check(result == reference, "Recalculated aggregates differ. Inspect the new output.")
            print("Exported seven results matching the reference aggregates.")
    except (ValueError, OSError, KeyError) as error:
        args.error(str(error))


if __name__ == "__main__":
    main()
