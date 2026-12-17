"""Reduce preselected TCGA somatic MAF rows to local participant and gene tables."""

import csv
import gzip
import hashlib
import io
import json
import os
import re
import stat
import zlib
from contextlib import ExitStack, contextmanager
from pathlib import Path

from .. import ROOT, check, destination, sha
from . import provenance
from .catalog import profile
from .inputs import MISSING, SYMBOL


# Accept a complete sample, vial or aliquot. Never join on a shortened prefix.
BARCODE = re.compile(
    r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-(?:0[1-9]|40)"
    r"(?:[A-Z](?:-(?!00)[0-9]{2}[A-Z]-[A-Z0-9]{4}-[0-9]{2})?)?"
)
KEEP = {
    "Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Splice_Site",
    "Translation_Start_Site", "Frame_Shift_Del", "Frame_Shift_Ins",
    "In_Frame_Del", "In_Frame_Ins",
}
IGNORE = {
    "Silent", "Intron", "IGR", "RNA", "lincRNA", "Targeted_Region", "Splice_Region",
    "3'UTR", "5'UTR", "3'Flank", "5'Flank", "De_novo_Start_InFrame", "De_novo_Start_OutOfFrame",
}
COLUMNS = ("Tumor_Sample_Barcode", "Hugo_Symbol", "Variant_Classification")


def _unlinked(path):
    path = Path(path).absolute()
    check(not any(p.is_symlink() for p in (path, *path.parents)), "Use paths without links")
    return path


class _HashReader(io.RawIOBase):
    """Digest the bytes being parsed, including a gzip wrapper when present."""

    def __init__(self, file, digest):
        self.file = file
        self.digest = digest

    def readable(self):
        return True

    def readinto(self, buf):
        n = self.file.readinto(buf)
        if n:
            self.digest.update(memoryview(buf)[:n])
        return n


@contextmanager
def _source(path, digest, *, compressed=False, newline=None):
    info = path.lstat()
    check(stat.S_ISREG(info.st_mode) and info.st_nlink == 1 and not path.resolve().is_relative_to(ROOT),
          "Use regular external input files without links")
    with path.open("rb", buffering=0) as source:
        opened = os.fstat(source.fileno())
        check(os.path.samestat(info, opened) and opened.st_nlink == 1, "Input file changed")
        with io.BufferedReader(_HashReader(source, digest)) as raw:
            data = gzip.GzipFile(fileobj=raw, mode="rb") if compressed else raw
            with io.TextIOWrapper(data, encoding="utf-8-sig", newline=newline) as stream:
                yield stream


def _read_roster(path, code, digest):
    labels, patients = {}, set()
    with _source(path, digest, newline="") as stream:
        rows = csv.reader(stream, strict=True)
        check(next(rows, None) == ["sample_id", "project", "site", "label"], "Invalid roster header")
        for row in rows:
            where = f"Roster line {rows.line_num}."
            check(len(row) == 4, f"{where} Expected four columns.")
            sample, project, site, label = row
            check(project == code and label in {"0", "1"}, f"{where} Invalid roster project or label.")
            check(BARCODE.fullmatch(sample) and sample[5:7] == site, f"{where} Invalid tumor barcode or site.")
            check(sample[:12] not in patients, f"{where} Select one tumor sample per participant.")
            patients.add(sample[:12])
            labels[sample] = label
    check(0 < len(labels) <= 999999, "Invalid roster size")
    return labels


def _read_maf(path, labels, digest):
    check(path.name.endswith((".maf", ".maf.gz")), "Expected a .maf or .maf.gz file")
    hits = {sample: set() for sample in labels}
    counts = {sample: [0, 0, 0] for sample in labels}
    with _source(path, digest, compressed=path.suffix == ".gz") as stream:
        lines = enumerate(stream, 1)
        header = next((line for _, line in lines if not line.startswith("#")), "")
        fields = header.rstrip("\n").split("\t")
        check(all(name and name.strip() == name and name.isprintable() for name in fields)
              and len(set(fields)) == len(fields) and set(COLUMNS) <= set(fields),
              "Invalid or ambiguous MAF header")
        barcode, symbol, effect = (fields.index(name) for name in COLUMNS)
        status = fields.index("Mutation_Status") if "Mutation_Status" in fields else None
        seen = False
        for number, line in lines:
            where = f"MAF line {number}."
            row = line.rstrip("\n").split("\t")
            check(len(row) == len(fields) and "\x00" not in line, f"{where} Malformed MAF record.")
            sample, gene, kind = row[barcode], row[symbol], row[effect]
            check(sample in labels, f"{where} MAF sample absent from the selected roster.")
            check(status is None or row[status] == "Somatic", f"{where} Expected somatic MAF rows.")
            check(kind in KEEP or kind in IGNORE, f"{where} Unsupported MAF classification.")
            seen = True
            if kind in IGNORE:
                counts[sample][0] += 1
                continue
            if gene.lower() in MISSING:
                counts[sample][1] += 1
                continue
            counts[sample][2] += 1
            check(SYMBOL.fullmatch(gene) and "TCGA-" not in gene.upper(), f"{where} Invalid MAF gene symbol.")
            hits[sample].add(gene)
        check(seen, "Expected at least one MAF record")
    return hits, counts


def _write(folder, code, labels, hits, counts, source_hashes, manifest):
    folder = destination(_unlinked(folder))
    sites = sorted({sample[5:7] for sample in labels})
    check(len(sites) <= 999, "Too many sites for local IDs")
    site_ids = {site: f"S{i:03d}" for i, site in enumerate(sites, 1)}
    with ExitStack() as cleanup:
        folder.mkdir(mode=0o700, parents=True)
        cleanup.callback(folder.rmdir)

        def table(name, streams):
            path = folder / name
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            cleanup.callback(path.unlink)
            file = streams.enter_context(os.fdopen(fd, "w", encoding="utf-8", newline=""))
            return csv.writer(file, lineterminator="\n")

        with ExitStack() as streams:
            people = table("participants.csv", streams)
            genes = table("hits.csv", streams)
            people.writerow(("person_id", "project", "site", "label"))
            genes.writerow(("person_id", "gene"))
            for i, sample in enumerate(sorted(labels), 1):
                person = f"P{i:06d}"
                people.writerow((person, code, site_ids[sample[5:7]], labels[sample]))
                genes.writerows((person, gene) for gene in sorted(hits[sample]))

        def private_file(name, raw):
            path = folder / name
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            cleanup.callback(path.unlink)
            with os.fdopen(fd, "wb") as stream:
                stream.write(raw)

        if manifest is not None:
            observations = ((f"P{i:06d}", int(labels[s]), len(hits[s]), counts[s])
                            for i, s in enumerate(sorted(labels), 1))
            ledger, summary = provenance.document(
                code, *source_hashes, sha(folder / "participants.csv"), sha(folder / "hits.csv"),
                observations)
            private_file("import.json", ledger)
            manifest.update(schema=2, import_sha256=hashlib.sha256(ledger).hexdigest(),
                            import_counts=summary)
            private_file("study.json", (json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
        cleanup.pop_all()


def convert(code, roster, maf, destination, *, include_definition=False):
    """CLI imports request a four-file study. The low-level legacy mode emits only CSVs."""
    try:
        profile(code)
        roster_hash, maf_hash = hashlib.sha256(), hashlib.sha256()
        labels = _read_roster(_unlinked(roster), code, roster_hash)
        hits, counts = _read_maf(_unlinked(maf), labels, maf_hash)
        from .workspace import definition
        manifest = json.loads(definition(code)) if include_definition else None
        _write(destination, code, labels, hits, counts,
               (roster_hash.hexdigest(), maf_hash.hexdigest()), manifest)
    except (OSError, EOFError, UnicodeError, csv.Error, zlib.error, RuntimeError):
        raise ValueError("Could not read the roster or MAF or create the output tables") from None
