"""Shared paths and helpers for analysis/manbal-tmtc3."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "manbal-tmtc3"
A = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
RES = A / "results"
FIG = A / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

# Pull-down genotypes (Xie et al. 2026): TMTC3 intact = parental clone and TMTC2 KO; TMTC3 deficient = the other three
GENOTYPES = ["wt", "TMTC2", "TMTC3", "TMTC2_3", "TMTC1_4"]
INTACT = ["wt", "TMTC2"]
DEFICIENT = ["TMTC3", "TMTC2_3", "TMTC1_4"]
GENO_LABEL = {"wt": "Parental", "TMTC2": "TMTC2 KO", "TMTC3": "TMTC3 KO", "TMTC2_3": "TMTC2/3 KO",
              "TMTC1_4": "TMTC1-4 KO"}

CPTAC_TUMOR = ["BRCA", "CCRCC", "COAD", "GBM", "HNSCC", "LSCC", "LUAD", "OV", "PDAC", "UCEC"]
CPTAC_NORMAL = ["CCRCC", "COAD", "HNSCC", "LSCC", "LUAD", "OV", "PDAC", "UCEC"]
MANBAL_ENSG = "ENSG00000101363"
TMTC3_ENSG = "ENSG00000139324"


def write_tsv(df, name):
    RES.mkdir(parents=True, exist_ok=True)
    df.to_csv(RES / name, sep="\t", index=False, float_format="%.6g")


def pearson_vs(X, y, min_n):
    """Pearson r of each row of X (features x samples, NaN = missing) with vector y, pairwise complete.
    Returns (r, n); r is NaN where fewer than min_n pairs or a constant vector."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    ok = ~np.isnan(X) & ~np.isnan(y)[None, :]
    n = ok.sum(1)
    Xz = np.where(ok, X, 0.0)
    Yz = np.where(ok, y[None, :], 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mx = Xz.sum(1) / n
        my = Yz.sum(1) / n
        dx = np.where(ok, X - mx[:, None], 0.0)
        dy = np.where(ok, y[None, :] - my[:, None], 0.0)
        r = (dx * dy).sum(1) / np.sqrt((dx ** 2).sum(1) * (dy ** 2).sum(1))
    r[(n < min_n) | ~np.isfinite(r)] = np.nan
    return r, n


def spearman_vs(X, y, min_n):
    """Spearman rho of each row of X with y over pairwise-complete samples (ranks recomputed per pair set,
    average ranks for ties). Rows observed wherever y is observed are ranked in one batch."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    yok = ~np.isnan(y)
    ry_all = rankdata(y[yok])
    ok = ~np.isnan(X) & yok[None, :]
    n = ok.sum(1)
    r = np.full(X.shape[0], np.nan)
    full = (n == yok.sum()) & (n >= min_n)
    if full.any():
        RX = rankdata(X[full][:, yok], axis=1)
        dx = RX - RX.mean(1, keepdims=True)
        dy = ry_all - ry_all.mean()
        with np.errstate(invalid="ignore", divide="ignore"):
            r[full] = (dx * dy).sum(1) / np.sqrt((dx ** 2).sum(1) * (dy ** 2).sum())
    for i in np.where(~full & (n >= min_n))[0]:
        m = ok[i]
        a = rankdata(X[i, m])
        b = rankdata(y[m])
        if a.std() > 0 and b.std() > 0:
            r[i] = np.corrcoef(a, b)[0, 1]
    r[~np.isfinite(r)] = np.nan
    return r, n


def rank_of(values, ids, target, self_id):
    """Rank (1 = highest) of target among non-missing values, excluding the focal protein itself."""
    s = pd.Series(values, index=ids).drop(self_id, errors="ignore").dropna()
    return int((s > s[target]).sum()) + 1, len(s), float(s[target])
