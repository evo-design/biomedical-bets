"""Shared paths and helpers for the pancreas-visium-swaps analysis."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA  # noqa: E402

SLUG = "pancreas-visium-swaps"
A = REPO / "analysis" / SLUG
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG
D = DATA / SLUG
RES.mkdir(parents=True, exist_ok=True)


def auc(score, label):
    """Mann-Whitney AUC: probability that a spot inside the mask scores higher than one outside (ties count half)."""
    label = np.asarray(label, bool)
    r = stats.rankdata(score)
    n1, n0 = label.sum(), (~label).sum()
    return (r[label].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def descriptor():
    return pd.read_csv(A / "descriptor_tables.tsv", sep="\t", comment="#")


def write(df, name, index=False, float_format="%.6g"):
    df.to_csv(RES / name, sep="\t", index=index, float_format=float_format)
