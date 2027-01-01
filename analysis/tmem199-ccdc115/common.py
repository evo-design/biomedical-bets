"""Shared paths and helpers for analysis/tmem199-ccdc115."""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtri_exp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "tmem199-ccdc115"
A = REPO / "analysis" / SLUG
D = DATA / SLUG
DL = D / "dl"
TABLES = D / "tables"
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# rs312462 (GRCh38), synonymous in ALOX12 and near RNASEK; V-ATPase subunits and assembly factors
LEAD = ("17", 7010333)
TARGETS = ["TMEM199", "CCDC115", "ATP6V1F"]
ASSEMBLY = ["TMEM199", "CCDC115", "VMA21"]


def is_vatpase_subunit(symbol):
    """V-ATPase structural subunits: the ATP6V1 and ATP6V0 genes, TCIRG1 (Vo subunit a3, the one subunit gene without
    an ATP6V prefix), RNASEK (Vo subunit f), and the accessory subunits ATP6AP1 and ATP6AP2."""
    return symbol.startswith(("ATP6V1", "ATP6V0")) or symbol in ("TCIRG1", "ATP6AP1", "ATP6AP2", "RNASEK")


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
