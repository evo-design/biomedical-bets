"""Shared paths and helpers for analysis/maia-egg-receptor."""
import gzip
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "maia-egg-receptor"
DL = DATA / SLUG / "dl"
WORK = DATA / SLUG / "work"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# Genes followed in the oocyte data. JUNO is the egg receptor for sperm IZUMO1 (gene IZUMO1R, formerly FOLR4);
# CR2 is a B-cell complement receptor that eggs also make, a check that these libraries detect a B-cell-type receptor.
FOCUS = ["FCRL3", "IZUMO1R", "CD9", "ZP2", "ZP3", "CR2", "CD19", "MS4A1", "CD79A", "PTPRC",
         "FCRL1", "FCRL2", "FCRL5", "FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "FCGRT"]
ALIAS = {"IZUMO1R": ["FOLR4"]}
ONE = 1.0  # expression threshold (FPKM, RPKM, or TPM) for "made" by a cell


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    p = RES / name
    df.to_csv(p, sep="\t", index=False, float_format="%.6g")
    print(f"wrote {p} ({len(df)} rows)", flush=True)


def g026_genes():
    """Ensembl gene id (unversioned) -> (symbol, union-exon length) from the recount3 G026 annotation."""
    out = {}
    with gzip.open(DL / "recount3" / "human.gene_sums.G026.gtf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            name = re.search(r'gene_name "([^"]+)"', f[8])
            out[gid] = (name.group(1) if name else gid, float(f[5]))
    return out


def load_json(path):
    with open(path) as fh:
        return json.load(fh)
