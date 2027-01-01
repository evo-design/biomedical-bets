"""Shared paths, gene sets and helpers for analysis/ileum-colon-swaps."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

SLUG = "ileum-colon-swaps"
DATA = _DATA / SLUG
G1 = DATA / "geo" / "GSE193677"
G2 = DATA / "geo" / "GSE109142"
REF = DATA / "ref"
WORK = DATA / "work"
RES = HERE / "results"
FIG = HERE / "figures"

COUNTS = G1 / "GSE193677_MSCCR_Biopsy_counts.txt.gz"
ADJ = G1 / "GSE193677_MSCCR_Biopsy_adjcounts.txt.gz"
SERIES1 = G1 / "GSE193677_series_matrix.txt.gz"
RAW2 = G2 / "GSE109142_RAW.tar"
SERIES2 = G2 / "GSE109142_series_matrix.txt.gz"
HGNC = REF / "hgnc_complete_set.txt"

# Intermediate matrices written by 01_extract.py (genes x samples, float32)
LCPM = WORK / "gse193677_log2cpm.parquet"     # log2(CPM + 1) from raw counts, all genes with a symbol
ADJM = WORK / "gse193677_adj.parquet"          # depositors' adjusted values, all genes with a symbol
E109 = WORK / "gse109142_tpm.parquet"          # GSE109142 TPM, all genes
SAMPLES = RES / "samples_gse193677.tsv"        # sample table (labels from the series matrix)
SAMPLES2 = RES / "samples_gse109142.tsv"

COLON = ["Rectum", "Sigmoid", "LeftColon", "Transverse", "RightColon", "Cecum"]
DISTAL = ["Rectum", "Sigmoid", "LeftColon"]
COLON_PRIO = {r: i for i, r in enumerate(COLON)}  # rectum first when one biopsy per patient is kept

# 10-gene small-intestinal enterocyte metaplasia score (SATB2-low enterocyte genes) and comparison scores
SCORE = ["ALDOB", "ABCG5", "CPS1", "MYRFL", "TM4SF20", "SLC7A9", "MALRD1", "GPD1", "AADAC", "TM4SF4"]
PANETH = ["DEFA5", "DEFA6", "REG3A", "LYZ", "PRSS2", "ITLN2"]
PYLORIC = ["MUC6", "TFF2", "AQP5", "PGC"]
SI12 = ["FABP6", "SLC10A2", "APOA1", "APOA4", "APOB", "RBP2", "SI", "ANPEP", "MME", "FABP2", "CYP3A4", "MEP1A"]

# Identity rules
RULE_A_GENES = ["HOXA13", "FABP6"]                   # two-marker rule, cut at healthy midpoints
RULE_B_ILEAL = ["FABP6", "SLC10A2", "APOA4"]         # composite ileal index = mean(ileal) - mean(colonic)
RULE_B_COLONIC = ["HOXA13", "HOXB13"]
RULE_GENES = sorted(set(RULE_A_GENES + RULE_B_ILEAL + RULE_B_COLONIC))

# Sex-chromosome genes for the sex check
Y_GENES = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y"]
X_GENE = "XIST"


def series_meta(path):
    """Sample table from a GEO series matrix: one row per sample, characteristics as columns."""
    rows = {}
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if not line.startswith("!Sample_"):
                continue
            parts = line.rstrip("\n").split("\t")
            key, vals = parts[0], [v.strip('"') for v in parts[1:]]
            if key == "!Sample_characteristics_ch1":
                k = vals[0].split(":")[0].strip()
                rows[k] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
            elif key not in rows:
                rows[key] = vals
    return pd.DataFrame(rows)


def zmean(E, genes):
    """Mean of per-gene z-scores across the samples in E (genes x samples)."""
    g = [x for x in genes if x in E.index]
    sub = E.loc[g].astype(float)
    z = sub.sub(sub.mean(1), axis=0).div(sub.std(1, ddof=0) + 1e-8, axis=0)
    return z.mean(0), g


def rawmean(E, genes):
    g = [x for x in genes if x in E.index]
    return E.loc[g].astype(float).mean(0)


def write_tsv(df, name, **kw):
    RES.mkdir(exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=kw.pop("index", False), float_format=kw.pop("float_format", "%.6g"), **kw)
