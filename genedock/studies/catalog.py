"""Study profiles are ordinary JSON files. No executable plugins or remote lookups."""

from .. import ROOT, check, load

CODES = tuple("""
ACC BLCA BRCA CESC CHOL COAD DLBC ESCA GBM HNSC KICH KIRC KIRP LAML LGG LIHC
LUAD LUSC MESO OV PAAD PCPG PRAD READ SARC SKCM STAD TGCT THCA THYM UCEC UCS UVM
""".split())


def profile(code):
    """Resolve a known study without interpreting input as a path."""
    check(code in CODES, "Unknown project. Use studies list to see the project codes.")
    path = ROOT / "studies" / (code + ".json")
    check(not path.is_symlink() and path.resolve().parent == ROOT / "studies",
          "Invalid study profile path")
    spec = load(path)
    check(isinstance(spec, dict) and set(spec) == {"name", "group", "project", "source", "review"}
          and all(isinstance(x, str) and x.isprintable() and 0 < len(x.strip()) <= 300
                  for x in spec.values())
          and spec["project"] == code
          and spec["source"] == "https://portal.gdc.cancer.gov/projects/TCGA-" + code,
          "Study profile is inconsistent")
    return spec


def validate_catalog():
    files = {p.stem for p in (ROOT / "studies").glob("*.json")}
    check(len(set(CODES)) == len(CODES) and files == set(CODES), "Unexpected study catalog")
    for code in CODES:
        profile(code)
