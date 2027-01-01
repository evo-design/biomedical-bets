"""Shared paths and helpers for analysis/gdap2-retromer."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "gdap2-retromer"
A = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
TABLES = DATA / SLUG / "tables"
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


def bh(p):
    """Benjamini-Hochberg q values."""
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def daly(kind):
    """A Daly et al. 2023 protein table written by 01_tables.py ('normalised' or 'raw'): data with positional column
    names c0, c1, ... and the six header rows (header.tsv) that label them."""
    d = pd.read_csv(TABLES / f"daly_{kind}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    h = pd.read_csv(TABLES / f"daly_{kind}_header.tsv", sep="\t", dtype=str, keep_default_na=False)
    return d, h
