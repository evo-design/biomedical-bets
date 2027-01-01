"""Shared settings and file loaders for analysis/oskm-clock-polarity.

Inputs are read from DATA/oskm-clock-polarity/ (see fetch_data.sh); outputs go to results/ in this folder.
"""
import gzip
import re
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "oskm-clock-polarity"
DL = DATA / SLUG
RES = HERE / "results"
G_BETA = DL / "GSE165179_Matrix_processed_transient.txt.gz"   # transient reprogramming, EPIC, processed betas
G_SM = DL / "GSE165179_series_matrix.txt.gz"
H_BETA = DL / "GSE40279_average_beta.txt.gz"                   # Hannum blood 450K
H_SM = DL / "GSE40279_series_matrix.txt.gz"
D_SM = DL / "GSE51954_series_matrix.txt.gz"                    # sun-exposed and protected dermis and epidermis

T_CUT = 10          # |age t| for the age-hyper and age-hypo CpG sets (Hannum, beta ~ age + sex)
N_CLOCK = 2500      # CpGs per polarity-specific clock (most extreme age t, chosen inside each training fold)
ALPHAS = np.logspace(-3, 3, 13)
GROUPS = {"Transiently reprogrammed fibroblast": "OFF", "Failed to transiently reprogram fibroblast": "FAILED",
          "Negative control fibroblast": "NEG", "Transient reprogramming intermediate": "ON",
          "Failing to transiently reprogram intermediate": "FAILING_INT", "Negative control intermediate": "NEG_INT",
          "iPSC": "iPSC", "Fibroblast": "FIB0"}


def age_t(Y, age, male):
    """OLS of each row of Y (features x samples) on age + male; returns the age slope and its t."""
    X = np.column_stack([np.ones_like(age), age, male])
    XtX_inv = np.linalg.inv(X.T @ X)
    B = Y @ X @ XtX_inv.T
    resid = Y - B @ X.T
    s2 = (resid ** 2).sum(axis=1) / (Y.shape[1] - X.shape[1])
    return B[:, 1], B[:, 1] / np.sqrt(s2 * XtX_inv[1, 1])


def hannum_meta():
    """Sample source names, age (years), and sex (1 = male) from the GSE40279 series matrix header."""
    src = age = sex = None
    with gzip.open(H_SM, "rt") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            p = [v.strip('"') for v in line.rstrip("\n").split("\t")]
            if p[0] == "!Sample_source_name_ch1":
                src = p[1:]
            elif p[0] == "!Sample_characteristics_ch1" and p[1].startswith("age (y)"):
                age = [float(v.split(": ")[1]) for v in p[1:]]
            elif p[0] == "!Sample_characteristics_ch1" and p[1].startswith("gender"):
                sex = [1.0 if v.split(": ")[1] == "M" else 0.0 for v in p[1:]]
    if src is None or age is None or sex is None:
        raise ValueError("GSE40279 series matrix: source, age, or gender missing")
    return pd.DataFrame({"src": src, "age": age, "male": sex}).set_index("src")


def read_hannum(meta):
    hb = pd.read_csv(H_BETA, sep="\t", index_col=0, dtype={c: np.float32 for c in meta.index})
    return hb[meta.index.tolist()]


def gill_meta():
    """GSE165179 sample table: title, group, day, donor, experiment, donor age."""
    rows, chars = {}, []
    with gzip.open(G_SM, "rt") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            p = line.rstrip("\n").split("\t")
            vals = [v.strip('"') for v in p[1:]]
            if p[0] == "!Sample_characteristics_ch1":
                chars.append(vals)
            elif p[0] in ("!Sample_title", "!Sample_geo_accession"):
                rows[p[0]] = vals
    m = pd.DataFrame({"gsm": rows["!Sample_geo_accession"], "title": rows["!Sample_title"]})
    for c in chars:
        k = c[0].split(": ")[0]
        m[k] = [v.split(": ", 1)[1] for v in c]
    m["grp"] = m["cell type"].map(GROUPS)
    if m.grp.isna().any():
        raise ValueError(f"unknown cell types: {sorted(m.loc[m.grp.isna(), 'cell type'].unique())}")
    m["day"] = m["length of reprogramming phase (days)"].astype(int)
    m["donor_age"] = m["donor age (years)"].astype(int)
    m["donor"] = m.title.str.extract(r"^(O\d)")[0]
    m["exp"] = m.title.str.extract(r"(exp\d)")[0]
    return m.set_index("title")


def read_gill(cg_only=False):
    """Processed beta values (the 'Detection Pval' columns are dropped); rows with any missing value are removed."""
    with gzip.open(G_BETA, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
    keep = [0] + [i for i, c in enumerate(hdr) if i > 0 and not c.startswith("Detection")]
    cols = [hdr[i] for i in keep[1:]]
    if len(cols) != 96 or len(set(cols)) != 96:
        raise ValueError(f"expected 96 unique beta columns, found {len(cols)}")
    M = pd.read_csv(G_BETA, usecols=keep, index_col=0, dtype={c: np.float32 for c in cols})
    if cg_only:
        M = M[M.index.str.startswith("cg")]
    return M.dropna()


def read_dermis():
    """GSE51954 dermis samples averaged per donor (over exposure sites); returns (donor table, donors x CpGs)."""
    rows, chars, data, intable = {}, [], [], False
    with gzip.open(D_SM, "rt") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                intable = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if intable:
                data.append(line.rstrip("\n"))
                continue
            p = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if p[0] in ("!Sample_title", "!Sample_geo_accession"):
                rows[p[0]] = p[1:]
            elif p[0] == "!Sample_characteristics_ch1":
                chars.append(p[1:])
    B = pd.read_csv(StringIO("\n".join(data)), sep="\t", index_col=0)
    B.columns = [c.strip('"') for c in B.columns]
    B.index = [i.strip('"') for i in B.index]
    dm = pd.DataFrame({"gsm": rows["!Sample_geo_accession"], "title": rows["!Sample_title"]})
    for c in chars:
        k = c[0].split(": ")[0]
        dm[k] = [x.split(": ", 1)[1] if ": " in x else "" for x in c]
    dm = dm[dm.tissue == "dermis"].copy()
    dm["age"] = dm.age.str.replace(">", "", regex=False).astype(float)   # one donor recorded as '>90' -> 90
    dm["dkey"] = (dm.age.astype(int).astype(str) + "_" + dm.gender + "_"
                  + dm.title.str.extract(r"(young|old)")[0] + "_" + dm.title.str.extract(r"(\d+)$")[0])
    dmean = B[dm.gsm].T.groupby(dm.dkey.values).mean()
    dd = dm.drop_duplicates("dkey").set_index("dkey").loc[dmean.index]
    dmean = dmean.loc[:, dmean.notna().all(0)]
    return dd, dmean


def pair_list(cols, kind):
    """(sample, same-donor same-day same-experiment negative control, day, donor) for one sample kind."""
    out = []
    for c in cols:
        m = re.match(rf"(O\d)_{kind}_(\d+)days_(exp\d)$", c)
        if m:
            n = f"{m.group(1)}_negative_control_{m.group(2)}days_{m.group(3)}"
            if n in cols:
                out.append((c, n, int(m.group(2)), m.group(1)))
    return out
