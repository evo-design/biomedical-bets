"""Shared helpers for analysis/mash-mouse-acss2-klb: paths, GEO parsers, annotation maps,
normalization, Welch differential expression, and cell-composition adjusted OLS.
"""
import collections
import gzip
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402,F401

SLUG = "mash-mouse-acss2-klb"
AN = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
RES = AN / "results"
WORK = DATA / SLUG / "work"
RES.mkdir(parents=True, exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)
GZ = {"method": "gzip", "mtime": 0}

# Lineage marker sets for composition-adjusted OLS (with activated HSC or quiescent HSC markers)
MARKERS_H = {
    "act": {
        "immune": ["PTPRC", "CD68", "C1QA", "LYZ", "CD3E", "TYROBP"],
        "hsc_act": ["COL1A1", "COL1A2", "COL3A1", "ACTA2", "TIMP1", "LUM"],
        "hep": ["ALB", "APOB", "CYP3A4", "HNF4A", "TTR", "SERPINA1"],
        "chol": ["KRT19", "KRT7", "EPCAM", "SOX9"],
    },
    "quies": {
        "immune": ["PTPRC", "CD68", "C1QA", "LYZ", "CD3E", "TYROBP"],
        "hep": ["ALB", "APOB", "CYP3A4", "HNF4A", "TTR", "SERPINA1"],
        "chol": ["KRT19", "KRT7", "EPCAM", "SOX9"],
        "endo": ["PECAM1", "VWF", "CDH5", "STAB2", "CLEC4G"],
        "hsc_q": ["LRAT", "RGS5", "DES", "PDGFRB", "COLEC11", "RELN"],
    },
}


# Mouse symbols for markers whose ortholog name differs from the capitalized human symbol (LYZ: macrophage
# lysozyme Lyz2; SERPINA1: first of the five mouse Serpina1 paralogs; CYP3A4: main liver Cyp3a gene).
MOUSE_MARKER_SYM = {"CYP3A4": "Cyp3a11", "LYZ": "Lyz2", "SERPINA1": "Serpina1a"}


def _to_mouse_sym(g):
    return MOUSE_MARKER_SYM.get(g, g[0] + g[1:].lower())


MARKERS_M = {
    k: {kk: [_to_mouse_sym(g) for g in vv] for kk, vv in v.items()}
    for k, v in MARKERS_H.items()
}

SREBP2_M = ["Sqle", "Hmgcr", "Hmgcs1", "Ldlr", "Insig1", "Idi1"]
SREBP2_H = ["SQLE", "HMGCR", "HMGCS1", "LDLR", "INSIG1", "IDI1"]
SREBP1_M = ["Fasn", "Acaca", "Scd1", "Srebf1"]
SREBP1_H = ["FASN", "ACACA", "SCD", "SREBF1"]


def parse_series_meta(path):
    """Parse a GEO series matrix header into a per-sample DataFrame."""
    rows = collections.OrderedDict()
    chars = []
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            key, vals = parts[0][8:], parts[1:]
            if key == "characteristics_ch1":
                chars.append(vals)
            else:
                k, i = key, 2
                while k in rows:
                    k = f"{key}_{i}"
                    i += 1
                rows[k] = vals
    df = pd.DataFrame(rows)
    for vals in chars:
        names = [v.split(":", 1)[0].strip() if ":" in v else "char" for v in vals]
        non_empty = [n for n in names if n]
        name = collections.Counter(non_empty).most_common(1)[0][0] if non_empty else "char"
        col, i = name, 2
        while col in df.columns:
            col = f"{name}_{i}"
            i += 1
        df[col] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
    return df


def parse_series_values(path):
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
    df.columns = [str(c).strip('"') for c in df.columns]
    df.index = [str(i).strip('"') for i in df.index]
    return df.apply(pd.to_numeric, errors="coerce")


def load_gene_maps():
    """Return (H_ENTREZ, H_ENS, M_ENTREZ, M_ENS) mapping gene IDs to official symbols."""
    def _gi(path):
        gi = pd.read_csv(path, sep="\t", dtype=str, usecols=["GeneID", "Symbol", "dbXrefs"])
        ens = {}
        for sym, x in zip(gi["Symbol"], gi["dbXrefs"]):
            for tok in str(x).split("|"):
                if tok.startswith("Ensembl:"):
                    ens[tok[8:]] = sym
        return dict(zip(gi["GeneID"], gi["Symbol"])), ens

    h_ent, h_ens = _gi(DL / "annot" / "Homo_sapiens.gene_info.gz")
    m_ent, m_ens = _gi(DL / "annot" / "Mus_musculus.gene_info.gz")
    mrk = pd.read_csv(DL / "annot" / "MRK_ENSEMBL.rpt", sep="\t", header=None, dtype=str)
    for sym, e in zip(mrk[1], mrk[5]):
        if isinstance(e, str) and e.startswith("ENSMUSG") and e not in m_ens:
            m_ens[e] = sym
    return h_ent, h_ens, m_ent, m_ens


def collapse_sum(df):
    df = df[~df.index.isna()]
    df = df[df.index.astype(str) != "nan"]
    df = df[df.index.astype(str) != ""]
    if df.index.duplicated().any():
        df = df.groupby(level=0).sum()
    return df


def log2cpm(counts):
    counts = counts.astype(float)
    lib = counts.sum(axis=0)
    return np.log2(counts.div(lib, axis=1) * 1e6 + 1.0)


def _lineage_scores(sub, marker_dict):
    sc = {}
    for k in sorted(marker_dict):
        pres = [g for g in marker_dict[k] if g in sub.index]
        if len(pres) >= 2:
            s = sub.loc[pres]
            z = s.sub(s.mean(axis=1), axis=0).div(s.std(axis=1).replace(0, np.nan), axis=0)
            sc[k] = z.mean(axis=0)
    return pd.DataFrame(sc, index=sub.columns)


def _ols_adj(sub, ncase, nctrl, marker_dict):
    lin = _lineage_scores(sub, marker_dict)
    y = np.array([1.0] * ncase + [0.0] * nctrl)
    X = np.column_stack([np.ones(len(y)), y] + [np.nan_to_num(lin[c].values.astype(float)) for c in lin.columns])
    Y = np.nan_to_num(sub.values.T.astype(float))
    if len(y) <= X.shape[1]:
        # saturated: no residual degrees of freedom (for example 3 vs 3 or 2 vs 2 with 6-7 parameters), so no estimate
        nan = np.full(Y.shape[1], np.nan)
        return nan, nan
    XtXi = np.linalg.pinv(X.T @ X)
    beta = XtXi @ (X.T @ Y)
    res = Y - X @ beta
    dfr = len(y) - X.shape[1]
    s2 = (res ** 2).sum(axis=0) / dfr
    se = np.sqrt(np.maximum(s2 * XtXi[1, 1], 1e-18))
    t = beta[1] / se
    p = 2.0 * stats.t.sf(np.abs(t), dfr)
    z = np.sign(t) * stats.norm.isf(np.clip(p, 1e-300, 1.0) / 2.0)
    return beta[1], np.clip(z, -20.0, 20.0)


def run_de(expr, case, ctrl, species, name):
    """Per-gene Welch differential expression + composition-adjusted OLS, saved to WORK."""
    case = [c for c in case if c in expr.columns]
    ctrl = [c for c in ctrl if c in expr.columns]
    if len(case) < 2 or len(ctrl) < 2:
        raise RuntimeError(f"{name}: too few samples case={len(case)} ctrl={len(ctrl)}")
    sub = expr[case + ctrl]
    mc = sub[case].mean(axis=1)
    mt = sub[ctrl].mean(axis=1)
    keep = np.maximum(mc, mt) >= 0.5
    sub = sub[keep]
    mc, mt = mc[keep], mt[keep]
    t, p = stats.ttest_ind(sub[case].values, sub[ctrl].values, axis=1, equal_var=False)
    p = np.nan_to_num(p, nan=1.0)
    t = np.nan_to_num(t, nan=0.0)
    z = np.clip(np.sign(t) * stats.norm.isf(np.clip(p, 1e-300, 1.0) / 2.0), -20.0, 20.0)
    out = pd.DataFrame({
        "mean_case": mc, "mean_ctrl": mt, "lfc": mc - mt,
        "t": t, "p": p, "z": z,
    }, index=sub.index)
    md = MARKERS_H if species == "human" else MARKERS_M
    for k in ("act", "quies"):
        b, za = _ols_adj(sub, len(case), len(ctrl), md[k])
        out[f"lfc_adj_{k}"] = b
        out[f"z_adj_{k}"] = za
    out["n_case"] = len(case)
    out["n_ctrl"] = len(ctrl)
    out = out.sort_index()
    out.index.name = "symbol"
    out.to_csv(WORK / f"{species}_{name}.tsv.gz", sep="\t", float_format="%.6g", compression=GZ)
    return out
