"""Shared helpers for analysis/loxl4-mash-mice: paths, GEO parsers, normalization and per-gene statistics.

Every contrast is summarized per gene by the log2 fold change, a Welch z score, a z score adjusted for a collagen
score (COL1A1, COL1A2, COL3A1), the ratio of the gene's log2 fold change to the collagen log2 fold change, and the
slope of the gene on the collagen score across all samples of the cohort or model.
"""
import gzip
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402,F401

SLUG = "loxl4-mash-mice"
AN = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
RES = AN / "results"
INT = DATA / SLUG / "work"          # per-gene tables of every contrast (large, not committed)
RES.mkdir(parents=True, exist_ok=True)
GZ = {"method": "gzip", "mtime": 0}   # gzip without a timestamp, so outputs are byte-identical across runs
INT.mkdir(parents=True, exist_ok=True)

COLLAGEN = {"human": ["COL1A1", "COL1A2", "COL3A1"], "mouse": ["Col1a1", "Col1a2", "Col3a1"]}
LOX_H = ["LOX", "LOXL1", "LOXL2", "LOXL3", "LOXL4"]
NAMED_H = ["DDR1", "ROCK2", "CYSLTR1", "PDE1B", "FLT4"]
MARK_H = ["COL1A1", "COL1A2", "COL3A1", "LUM", "TIMP1"]
PANEL_H = LOX_H + NAMED_H + MARK_H
PANEL_M = [g[0] + g[1:].lower() for g in PANEL_H]


def series_meta(path):
    """Parse a GEO series matrix header into a per-sample DataFrame (index = GSM)."""
    rows, chars = {}, []
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            p = line.rstrip("\n").split("\t")
            key = p[0][8:]
            vals = [x.strip('"') for x in p[1:]]
            if key == "characteristics_ch1":
                chars.append(vals)
            else:
                rows.setdefault(key, vals)
    df = pd.DataFrame({k: v for k, v in rows.items()
                       if k in ("title", "geo_accession", "source_name_ch1", "description")})
    for vals in chars:
        k = next((v.split(":", 1)[0].strip().lower().replace(" ", "_") for v in vals if ":" in v), None)
        if k is None:
            continue
        df[k] = [v.split(":", 1)[1].strip() if ":" in v else np.nan for v in vals]
    return df.set_index("geo_accession")


def series_values(path):
    """Read the expression table of a GEO series matrix (microarray)."""
    lines, on = [], False
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                on = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if on:
                lines.append(line)
    df = pd.read_csv(StringIO("".join(lines)), sep="\t", index_col=0)
    df.columns = [c.strip('"') for c in df.columns]
    df.index = [str(i).strip('"') for i in df.index]
    return df.apply(pd.to_numeric, errors="coerce")


def log2cpm(counts):
    counts = counts.astype(float)
    return np.log2(counts / counts.sum(axis=0) * 1e6 + 1.0)


def collapse_symbols(expr, symbols):
    expr = expr.copy()
    expr.index = pd.Index(symbols, dtype=object)
    expr = expr[expr.index.notna() & (expr.index != "")]
    return expr.groupby(level=0).mean()


def collagen_score(expr, species):
    g = [x for x in COLLAGEN[species] if x in expr.index]
    if len(g) < 2:
        raise RuntimeError(f"collagen genes missing: {g}")
    return expr.loc[g].mean(axis=0)


def welch(expr, case, ctrl):
    a, b = expr[case].values, expr[ctrl].values
    lfc = np.nanmean(a, axis=1) - np.nanmean(b, axis=1)
    t, p = stats.ttest_ind(a, b, axis=1, equal_var=False, nan_policy="omit")
    t, p = np.asarray(t, float), np.asarray(p, float)
    z = np.sign(t) * stats.norm.isf(np.clip(p, 1e-300, 1) / 2)
    return lfc, z


def ols_group_z(expr, group, covars):
    """z of the group coefficient in y ~ 1 + group + covars, for every gene (rows)."""
    n = len(group)
    X = np.column_stack([np.ones(n), group] + [np.asarray(c, float) for c in covars])
    Y = expr.values.T
    XtXi = np.linalg.pinv(X.T @ X)
    beta = XtXi @ X.T @ Y
    res = Y - X @ beta
    dfr = n - X.shape[1]
    s2 = (res ** 2).sum(axis=0) / dfr
    se = np.sqrt(np.maximum(s2 * XtXi[1, 1], 1e-30))
    t = beta[1] / se
    p = 2 * stats.t.sf(np.abs(t), dfr)
    return np.sign(t) * stats.norm.isf(np.clip(p, 1e-300, 1) / 2)


def slope_on(expr, x):
    """Per-gene OLS slope of expression on x."""
    x = np.asarray(x, float)
    xc = x - x.mean()
    Y = expr.values
    Yc = Y - Y.mean(axis=1, keepdims=True)
    return (Yc @ xc) / (xc @ xc)


def analyse(expr, case, ctrl, species, name, slope_samples):
    """Per-gene table for one contrast: lfc, z, collagen-adjusted z, ratio to collagen lfc, slope on collagen."""
    case = [c for c in case if c in expr.columns]
    ctrl = [c for c in ctrl if c in expr.columns]
    if len(case) < 3 or len(ctrl) < 2:
        raise RuntimeError(f"{name}: too few samples case={len(case)} ctrl={len(ctrl)}")
    sub = expr[case + ctrl]
    cs = collagen_score(sub, species)
    lfc, z = welch(sub, case, ctrl)
    grp = np.array([1.0] * len(case) + [0.0] * len(ctrl))
    zadj = ols_group_z(sub, grp, [cs.values])
    ss = [s for s in slope_samples if s in expr.columns]
    b = slope_on(expr[ss], collagen_score(expr[ss], species).values)
    col_lfc = float(cs[case].mean() - cs[ctrl].mean())
    df = pd.DataFrame({"lfc": lfc, "z": z, "z_coladj": zadj, "slope_col": b,
                       "mean_log2": sub.mean(axis=1).values}, index=sub.index)
    df["ratio_col"] = df["lfc"] / col_lfc
    df.index.name = "gene"
    meta = dict(name=name, n_case=len(case), n_ctrl=len(ctrl), col_lfc=col_lfc, n_slope=len(ss))
    return df, meta


def save_contrast(df, meta, prefix):
    df.to_csv(INT / f"{prefix}.tsv.gz", sep="\t", float_format="%.6g", compression=GZ)
    return meta


def load_contrast(prefix):
    return pd.read_csv(INT / f"{prefix}.tsv.gz", sep="\t", index_col=0)
