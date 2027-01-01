"""Shared paths, constants, and loaders for analysis/cd163l1-leaked-enzymes."""
import csv
import json
import math
import sys
from pathlib import Path

from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "cd163l1-leaked-enzymes"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# The haplotype is named by the CD163L1 Asp588Asn missense rs4072797 (GRCh38 chr12:7,396,413 C>T; T encodes Asn588).
# rs76502535 (chr12:7,407,872 C>T) is in complete linkage disequilibrium with it in Europeans (r2 1, D' 1).
LEAD = "rs4072797"
VARIANTS = {"rs4072797": (7396413, 7549009), "rs76502535": (7407872, 7560468)}   # GRCh38, GRCh37 positions
HAP_ALLELE, OTHER_ALLELE = "T", "C"

# Proteins read from the UK Biobank Olink files, with the GWAS Catalog accession of each study.
OLINK = ["GPI", "SORD", "GSR", "ASS1", "DNPEP", "BLMH", "CD163", "NPTX2", "PCBD1", "NADK"]

# Pan-UK Biobank serum biochemistry (UK Biobank field codes)
PANUKB = {"30650": "AST", "30620": "ALT", "30730": "GGT", "30610": "ALP"}

# PubMed IDs of the catalogued studies with rows on the haplotype (labels for tables and figures)
STUDY = {
    "39789286": ("UK Biobank", "Olink", "plasma"),
    "35078996": ("AGES-Reykjavik", "SomaScan", "serum"),
    "35870639": ("AASK (African American adults with hypertensive kidney disease)", "SomaScan", "serum"),
    "34648354": ("Fenland", "SomaScan", "plasma"),
    "42054495": ("CSF study (2026)", "SomaScan", "CSF"),
    "39528825": ("CSF study (2024)", "SomaScan", "CSF"),
    "26838040": ("Iceland", "clinical chemistry", "serum"),
    "29403010": ("BioBank Japan", "clinical chemistry", "serum"),
    "38626723": ("Korea", "clinical chemistry", "serum"),
    "42097137": ("UK Biobank (second analysis)", "Olink", "plasma"),
}

GWS = 5e-8   # genome-wide significance


def z_from_p(p):
    """Two-sided normal z for a P value (works for P values far below double precision of 1 - p)."""
    return float(stats.norm.isf(p / 2))


def se_from_beta_p(beta, p):
    return abs(beta) / z_from_p(p)


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, cols):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r[c]) for c in cols) + "\n")


def fmt(x):
    if isinstance(x, float):
        if math.isnan(x):
            return "NA"
        return f"{x:.6g}"
    return str(x)


def load_json(path):
    with open(path) as f:
        return json.load(f)
