"""Read only the STRING and Reactome fields used by the benchmark."""

import gzip
import re
from collections import defaultdict
from dataclasses import dataclass

from .. import check

GENE = re.compile(r"(ENSG[0-9]{11})(?:\.[0-9]+)?")
PROTEIN = re.compile(r"9606\.ENSP[0-9]{11}")
SYMBOL_PRIORITY = {
    "Ensembl_HGNC_symbol": 0,
    "Ensembl_HGNC": 1,
    "UniProt_GN_Name": 2,
    "BLAST_UniProt_GN": 3,
}


@dataclass(frozen=True)
class Identifiers:
    proteins: dict      # STRING protein to gene
    symbols: dict       # Gene to selected symbol or None
    numbers: dict       # Gene to selected Entrez ID or None
    shared_symbols: set
    shared_numbers: set


def _assign(loci, candidates):
    """Reject ambiguous best-tier names, including names on unresolved proteins."""
    owners = defaultdict(set)
    choices = defaultdict(dict)
    for protein, genes in loci.items():
        for value, tier in candidates[protein]:
            owners[value].update(genes or {protein})
            if len(genes) == 1:
                gene, = genes
                ranks = choices[gene]
                ranks[value] = min(tier, ranks.get(value, tier))

    shared = {value for value, ids in owners.items() if len(ids) > 1}
    selected = {}
    for gene, ranks in choices.items():
        best = min(ranks.values())
        names = [name for name in ranks if ranks[name] == best]
        if len(names) == 1 and names[0] not in shared:
            selected[gene] = names[0]
    return selected, shared


def identifiers(path):
    loci = defaultdict(set)
    symbols = defaultdict(set)
    numbers = defaultdict(set)
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        fields = next(stream, "").strip().lstrip("#").split("\t")
        check(fields == ["string_protein_id", "alias", "source"], "Invalid STRING aliases")
        for line in stream:
            protein, value, source = line.rstrip("\r\n").split("\t")
            check(PROTEIN.fullmatch(protein), "Invalid STRING protein identifier")
            genes = loci[protein]
            if source in {"Ensembl_gene", "Ensembl_HGNC_ensembl_gene_id", "Ensembl"}:
                if match := GENE.fullmatch(value):
                    genes.add(match[1])
            elif source in SYMBOL_PRIORITY:
                if value and value.isprintable() and not any(c.isspace() for c in value):
                    symbols[protein].add((value.upper(), SYMBOL_PRIORITY[source]))
            elif source == "Ensembl_HGNC_entrez_id" and re.fullmatch("[1-9][0-9]*", value):
                numbers[protein].add((value, 0))

    proteins = {p: next(iter(ids)) for p, ids in loci.items() if len(ids) == 1}
    genes = sorted(set(proteins.values()))
    check(genes, "No unique gene mappings")
    names, shared_names = _assign(loci, symbols)
    ids, shared_ids = _assign(loci, numbers)
    return Identifiers(proteins, {g: names.get(g) for g in genes},
                       {g: ids.get(g) for g in genes}, shared_names, shared_ids)


def physical(path, proteins):
    links = {}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        check(next(stream, "").split() == ["protein1", "protein2", "combined_score"],
              "Invalid STRING physical link header")
        for line in stream:
            first, second, score = line.split()
            check(PROTEIN.fullmatch(first) and PROTEIN.fullmatch(second)
                  and re.fullmatch("[0-9]{1,4}", score) and 0 <= int(score) <= 1000,
                  "Invalid STRING link")
            a, b = proteins.get(first), proteins.get(second)
            if int(score) >= 700 and a and b and a != b:
                key = (a, b) if a < b else (b, a)
                links[key] = max(links.get(key, 0), int(score) / 1000)
    check(links, "No physical links")
    return links


def memberships(path, index):
    names, pairs = {}, set()
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            raw, pathway, _, name, _, species = line.rstrip("\r\n").split("\t")
            match = GENE.fullmatch(raw)
            if species != "Homo sapiens" or not match:
                continue
            check(re.fullmatch("R-HSA-[0-9]+", pathway) and name.strip(),
                  "Invalid human pathway")
            if match[1] in index:
                check(names.setdefault(pathway, name) == name, "Inconsistent pathway name")
                pairs.add((pathway, index[match[1]]))
    check(pairs, "No pathway memberships")
    return sorted(pairs)
