"""Shared paths and small helpers for analysis/somascan-legacy-names (imported by the numbered scripts)."""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "somascan-legacy-names"
DL = DATA / SLUG / "dl"          # downloads (fetch_data.sh)
TAB = DATA / SLUG / "tables"     # sheets extracted from the workbooks (01_extract.py)
RES = HERE / "results"           # small result tables kept in the repository
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# The three reagents and the genes involved: printed label (legacy name) and measured gene (current annotation)
CONFLICT = [("10569_28", "SCGB1A1", "MFAP2"), ("6373_54", "SEMG2", "DLK1"), ("9275_2", "CTSL", "SIGLEC5")]
WINDOW = 1_000_000               # cis window around a transcription start site (bp), as in the nomination study


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"no rows to write to {path}")
    if fields is None:   # union of keys, in first-seen order; missing values left empty
        fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
