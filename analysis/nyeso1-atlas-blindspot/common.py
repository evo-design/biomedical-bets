"""Shared paths, gene sets and helpers for analysis/nyeso1-atlas-blindspot (imported by the numbered scripts)."""
import csv
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "nyeso1-atlas-blindspot"
DL = DATA / SLUG                 # downloads (fetch_data.sh)
RES = HERE / "results"           # small result tables kept in the repository
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
HG38 = PUBLIC / "hg38" / "hg38.fa"

# Cancer-testis genes with a near-identical paralog, and single-copy cancer-testis or germ-cell genes (genes absent
# from HPA are reported as absent).
DUP = ["CTAG1A", "CTAG1B", "XAGE1A", "XAGE1B", "GAGE1", "GAGE2A", "GAGE2B", "GAGE2C", "GAGE2D", "GAGE2E", "GAGE4",
       "GAGE5", "GAGE6", "GAGE7", "GAGE8", "GAGE10", "GAGE12B", "GAGE12C", "GAGE12D", "GAGE12E", "GAGE12F", "GAGE12G",
       "GAGE12H", "GAGE12I", "GAGE12J", "GAGE13", "SPANXB1", "CT45A1", "CT45A3", "CT45A5", "CT47A1", "CT47A2", "MAGEA9",
       "MAGEA9B", "MAGEA2", "MAGEA2B", "MAGEA3", "MAGEA6", "SSX2", "SSX2B"]
SINGLE = ["MAGEA4", "MAGEA1", "CTAG2", "PRAME", "MAGEC2", "MAGEB2", "SYCP1", "DAZL"]
ALL = DUP + SINGLE

# Ten paralog pairs for the identity comparison
PAIRS = [("CTAG1A", "CTAG1B"), ("MAGEA2", "MAGEA2B"), ("SSX2", "SSX2B"), ("GAGE12F", "GAGE12G"), ("XAGE1A", "XAGE1B"),
         ("CT47A1", "CT47A2"), ("MAGEA9", "MAGEA9B"), ("GAGE2A", "GAGE12J"), ("MAGEA3", "MAGEA6"), ("CT45A1", "CT45A3")]

# Read-level features in the authors' alignments: identical copies are merged into one feature
FEATURES = {"NY-ESO-1": ["CTAG1A", "CTAG1B"], "CTAG2": ["CTAG2"], "MAGEA4": ["MAGEA4"], "MAGEA3": ["MAGEA3"],
            "MAGEA6": ["MAGEA6"], "MAGEA2/2B": ["MAGEA2", "MAGEA2B"], "SSX2/2B": ["SSX2", "SSX2B"],
            "XAGE1A/B": ["XAGE1A", "XAGE1B"]}
RUNS = {  # SRA run -> GEO sample (GSE112013) -> donor and replicate, as in the GEO and SRA records
    "SRR6860519": ("GSM3052917", 1, 1), "SRR6860520": ("GSM3052918", 1, 2), "SRR6860521": ("GSM3052919", 2, 1),
    "SRR6860522": ("GSM3052920", 2, 2), "SRR6860523": ("GSM3052921", 3, 1), "SRR6860524": ("GSM3052922", 3, 2)}
GERM_TYPES = ["undifferentiated spermatogonia", "differentiating spermatogonia", "early primary spermatocytes",
              "late primary spermatocytes", "early spermatids", "late spermatids"]


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"no rows to write to {path}")
    if fields is None:
        fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


def gtf_records(genes, feature):
    """GENCODE v44 records of one feature type ('gene', 'transcript', 'exon') for the named genes."""
    want = set(genes)
    out = []
    with gzip.open(GTF, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] != feature:
                continue
            m = re.search(r'gene_name "([^"]+)"', p[8])
            if not m or m.group(1) not in want:
                continue
            attrs = dict(re.findall(r'(\S+) "([^"]*)"', p[8]))
            attrs["tags"] = re.findall(r'tag "([^"]+)"', p[8])
            out.append(dict(chrom=p[0], start=int(p[3]), end=int(p[4]), strand=p[6], gene=m.group(1), attrs=attrs))
    missing = want - {r["gene"] for r in out}
    if missing:
        raise ValueError(f"genes not found in {GTF}: {sorted(missing)}")
    return out
