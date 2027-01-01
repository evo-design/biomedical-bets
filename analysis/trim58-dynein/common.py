"""Shared paths and helpers for analysis/trim58-dynein."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtri_exp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "trim58-dynein"
A = REPO / "analysis" / SLUG
D = DATA / SLUG
DL = D / "dl"
TABLES = D / "tables"
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# The TRIM58 missense lead (rs1339847, GRCh38) and the ARHGEF3 platelet locus used as a comparison
LEAD = ("1", 247875992)
ARHGEF3 = ("3", 56815721)
# Cytoplasmic dynein-1 subunits and the dynactin / LIS1 machinery that works with it
DYNEIN1 = ["DYNC1H1", "DYNC1I1", "DYNC1I2", "DYNC1LI1", "DYNC1LI2", "DYNLRB1", "DYNLRB2", "DYNLT1", "DYNLT3",
           "DYNLL1", "DYNLL2"]
PARTNERS = ["DCTN1", "DCTN2", "DCTN3", "DCTN4", "DCTN5", "DCTN6", "ACTR1A", "PAFAH1B1", "NDEL1"]
SIX = ["DYNC1H1", "DYNC1I2", "DYNC1LI2", "DYNLT3", "DYNLRB1", "DYNC1LI1"]


def table(name):
    """A supplementary sheet written by 01_tables.py, as strings, with chromosome and position columns added."""
    df = pd.read_csv(TABLES / f"{name}.tsv", sep="\t", dtype=str, keep_default_na=False)
    chrom = {"ST9": "Chromsome", "ST11": "Chromosome", "ST14": "Chromosome"}.get(name)
    if chrom:
        df["chr"] = df[chrom].str.replace(r"\.0$", "", regex=True)
        df["pos"] = pd.to_numeric(df["Position (hg38)"]).astype("int64")
    return df


def num(df, cols):
    for c in cols:
        df[c] = pd.to_numeric(df[c].replace({"": np.nan, "NA": np.nan, ".": np.nan}))
    return df


def z_from_log10p(log10p):
    """Two-sided z for a P value given as -log10 P (exact for very small P)."""
    lp = np.asarray(log10p, dtype=float)
    return -ndtri_exp(-lp * math.log(10) - math.log(2))


def se_from_beta_log10p(beta, log10p):
    """Standard error implied by an effect size and its two-sided -log10 P (the tables round SE to 0.01)."""
    return np.abs(np.asarray(beta, dtype=float)) / z_from_log10p(log10p)


def gwascat(rs):
    """Published associations of one rsID from the GWAS Catalog REST API v2 download (one file, or _p0, _p1, ...)."""
    files = [DL / "gwascat" / f"{rs}.json"]
    if not files[0].exists():
        files = sorted((DL / "gwascat").glob(f"{rs}_p*.json"), key=lambda f: int(f.stem.split("_p")[-1]))
    if not files:
        raise FileNotFoundError(f"no GWAS Catalog download for {rs}")
    rows = []
    for f in files:
        d = json.load(open(f))
        rows += d.get("_embedded", {}).get("associations", [])
    total = d["page"]["totalElements"]
    if total != len(rows) or len({a["association_id"] for a in rows}) != total:
        raise ValueError(f"{rs}: {total} associations but {len(rows)} downloaded")
    return rows


def write(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")
    print(f"wrote results/{name} ({len(df)} rows)")
