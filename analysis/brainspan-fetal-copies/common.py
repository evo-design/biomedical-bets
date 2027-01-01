"""Shared helpers for analysis/brainspan-fetal-copies (no network)."""
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

SLUG = "brainspan-fetal-copies"
D = _DATA / SLUG
RES = HERE / "results"
RES.mkdir(exist_ok=True)
sys.path.insert(0, str(D / "pylib"))   # pyBigWig and pyreadr, if fetch_data.sh had to install them

RELEASES = ["v10_genes", "v10_exons", "v3c_genes", "v3c_exons", "array_genes"]
# BrainSpan donor names of the two late-fetal donors (25 pcw and 26 pcw)
LATE = ["H376.V.51", "H376.V.52"]
# the four cross-donor pairs (late-fetal column, partner column), as donor|structure
PAIRS = [("H376.V.51|A1C", "H376.VIII.54|ITC"), ("H376.V.52|V1C", "H376.VIII.54|V1C"),
         ("H376.V.52|DFC", "H376.VIII.54|AMY"), ("H376.V.52|STC", "H376.IIB.52|HIP")]


def load(rel, values=True):
    """Columns metadata, rows metadata and the expression matrix (features x samples) of one release zip."""
    with zipfile.ZipFile(D / "releases" / f"{rel}.zip") as z:
        names = z.namelist()
        pick = lambda s: [n for n in names if n.endswith(s)][0]
        cm = pd.read_csv(z.open(pick("columns_metadata.csv")))
        rm = pd.read_csv(z.open(pick("rows_metadata.csv")))
        X = None
        if values:
            X = pd.read_csv(z.open(pick("expression_matrix.csv")), header=None, index_col=0).values.astype(np.float64)
            assert X.shape == (len(rm), len(cm)), (X.shape, len(rm), len(cm))
    cm["key"] = cm.donor_name + "|" + cm.structure_acronym
    return cm, rm, X


def corr_cols(L):
    """Pearson correlation between the columns of L (features x samples)."""
    Z = L - L.mean(0, keepdims=True)
    Z /= np.sqrt((Z ** 2).sum(0, keepdims=True))
    return Z.T @ Z


def age_days(a):
    """Age label to days after conception (birth at 266 days)."""
    a = str(a).strip()
    m = re.match(r"^(\d+)\s*pcw$", a)
    if m:
        return int(m.group(1)) * 7
    m = re.match(r"^(\d+)\s*mos$", a)
    if m:
        return 266 + int(m.group(1)) * 30.4
    m = re.match(r"^(\d+)\s*yrs$", a)
    if m:
        return 266 + int(m.group(1)) * 365.25
    raise ValueError(f"unknown age label {a!r}")


def kang_period(a):
    """Developmental period of Kang et al. 2011 (2 to 14)."""
    d = age_days(a)
    w = d / 7.0
    if d < 266:
        for lo, hi, p in [(8, 10, 2), (10, 13, 3), (13, 16, 4), (16, 19, 5), (19, 24, 6), (24, 38, 7)]:
            if lo <= w < hi:
                return p
        raise ValueError(a)
    y = (d - 266) / 365.25
    for hi, p in [(0.5, 8), (1, 9), (6, 10), (12, 11), (20, 12), (40, 13)]:
        if y < hi:
            return p
    return 14


STAGES = ["early_prenatal", "early_mid_prenatal", "late_mid_prenatal", "late_prenatal", "early_infancy",
          "late_infancy", "early_childhood", "late_childhood", "adolescence", "young_adulthood", "middle_adulthood"]


def fuma_stage(a):
    """FUMA's 11 BrainSpan developmental stages."""
    d = age_days(a)
    w = d / 7.0
    if d < 266:
        if w <= 12:
            return "early_prenatal"
        if w <= 18:
            return "early_mid_prenatal"
        if w <= 24:
            return "late_mid_prenatal"
        return "late_prenatal"
    mo = (d - 266) / 30.4
    y = (d - 266) / 365.25
    if mo < 6:
        return "early_infancy"
    if mo <= 18:
        return "late_infancy"
    if y < 6:
        return "early_childhood"
    if y < 12:
        return "late_childhood"
    if y < 20:
        return "adolescence"
    if y < 40:
        return "young_adulthood"
    return "middle_adulthood"
