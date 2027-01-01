"""Shared settings and helpers for the ipf-nk-capillary analysis.

Scoring rule:
  arrays   single-symbol probes, highest-mean probe per gene, log2 if the 95th percentile exceeds 100, quantile
           normalisation of all samples of a matrix;
  RNA-seq  log2(CPM + 1) (or the deposited log2 CPM), quantile normalisation;
  modules  per-gene z against the control lungs of the same matrix (SD floor 0.1); module raw score = mean gene z
           (scored if at least 60% of its genes are present); module z = raw score re-standardised to the controls.
           Controls are also scored leave-one-out (leaving out every sample of a donor where donors have several).
  NK-low   NK/cytotoxic module z below -2.
"""
import gzip
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

GEO = DATA / "ipf-nk-capillary" / "geo"
HGNC = PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv"
RES = HERE / "results"
FIG = HERE / "figures"
SITE = HERE.parents[1] / "site" / "assets" / "figures" / "ipf-nk-capillary"

NK_LOW = -2.0
SD_FLOOR = 0.1
MIN_FRAC = 0.6
MODULES = {
    "NK_CYTO": ["GZMB", "PRF1", "GNLY", "NKG7", "KLRD1", "KLRF1", "GZMH"],
    "TCELL": ["CD3E", "CD3D", "CD3G", "CD2", "CD28", "LCK", "TRAT1", "CD5", "CD6"],
    "NEUT": ["FCGR3B", "CXCR2", "CSF3R", "FPR1", "MNDA"],
    "MONO": ["CD14", "CSF1R", "FCN1", "VCAN", "CD300E"],
    "CAP": ["CA4", "EDNRB", "HPGD", "FCN3", "GPIHBP1", "APLNR", "TBX2", "SOSTDC1"],
    # comparison modules (not covariates of the fixed model): fibroblast/matrix and alveolar type 1 epithelium
    "FIB": ["COL1A1", "COL1A2", "COL3A1", "COL5A1", "FN1", "POSTN", "CTHRC1", "COMP"],
    "AT1": ["AGER", "CLIC5", "RTKN2", "EMP2", "SEMA3B"],
}
COVS = ["TCELL", "NEUT", "MONO", "CAP"]  # covariates of the fixed adjusted model

# strata: (name, site group). GSE150910 is scored within each stratum against that stratum's controls.
LTRC_STRATA = ["GSE47460-GPL14550", "GSE47460-GPL6480", "GSE32537", "GSE150910-LTRC"]
NONLTRC_STRATA = ["GSE134692", "GSE10667", "GSE110147", "GSE124685", "GSE213001", "GSE150910-nonLTRC"]
DECOMP_STRATA = LTRC_STRATA + NONLTRC_STRATA  # the 10 strata of the decomposition
# the 9 primary cohorts (GSE150910 counted once) for module medians
PRIMARY_COHORTS = ["GSE47460-GPL14550", "GSE47460-GPL6480", "GSE32537", "GSE150910-full", "GSE134692", "GSE10667",
                   "GSE110147", "GSE124685", "GSE213001"]
REPORT_ONLY = ["GSE53845", "GSE24206"]
DONOR_COHORTS = {"GSE124685", "GSE213001"}
SEED = 20261224
N_RANDOM = 500


def log(fh, *a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    if fh is not None:
        fh.write(s + "\n")
        fh.flush()


def dump(obj, path):
    def conv(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True, default=conv)
        f.write("\n")


# ---------------------------------------------------------------- GEO readers
def read_series_matrix(path, want_data=True):
    """Return (characteristics: gsm -> {key: value}, info: field -> list, data frame or None)."""
    op = gzip.open if str(path).endswith(".gz") else open
    info, char_rows, data_lines, in_table = {}, [], [], False
    with op(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                if not want_data:
                    break
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                data_lines.append(line)
                continue
            if line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                k = parts[0][1:]
                vals = [v.strip('"') for v in parts[1:]]
                if k == "Sample_characteristics_ch1":
                    char_rows.append(vals)
                else:
                    info.setdefault(k, vals)
    gsms = info["Sample_geo_accession"]
    chars = {g: {} for g in gsms}
    for vals in char_rows:
        for g, v in zip(gsms, vals):
            if ":" in v:
                k, val = v.split(":", 1)
                chars[g][k.strip().lower()] = val.strip()
    data = None
    if want_data and data_lines:
        data = pd.read_csv(io.StringIO("".join(data_lines)), sep="\t", index_col=0,
                           na_values=["null", "NA", "", "NaN"])
        data.index = data.index.astype(str)
    return chars, info, data


def _platform_table(lines):
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str)


def _table_lines(f):
    lines, started = [], False
    for line in f:
        if line.startswith("!platform_table_begin"):
            started = True
            continue
        if line.startswith("!platform_table_end"):
            break
        if started:
            lines.append(line)
    return lines


def load_annot_gds(path):
    """GEO platform .annot.gz: probe -> gene symbol, single-symbol probes only."""
    with gzip.open(path, "rt", errors="replace") as f:
        df = _platform_table(_table_lines(f))
    s = df.set_index("ID")["Gene symbol"].dropna()
    s = s[~s.str.contains("///")]
    s.index = s.index.astype(str)
    return s


def load_gpl14550(path):
    """GEO full platform table of GPL14550 (Agilent): probe -> GENE_SYMBOL, single-symbol probes only."""
    with open(path, errors="replace") as f:
        df = _platform_table(_table_lines(f))
    s = df.set_index("ID")["GENE_SYMBOL"].dropna()
    s = s[~s.str.contains("///")]
    s.index = s.index.astype(str)
    return s


def ens2sym():
    hg = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "ensembl_gene_id"])
    return hg.dropna(subset=["ensembl_gene_id"]).set_index("ensembl_gene_id")["symbol"]


# ---------------------------------------------------------------- processing
def collapse(data, p2s, fh=None, tag=""):
    """Probe matrix -> gene matrix (highest-mean probe per symbol); log2 if the 95th percentile exceeds 100."""
    common = data.index.intersection(p2s.index)
    X = data.loc[common].copy().apply(pd.to_numeric, errors="coerce")
    q95 = np.nanpercentile(X.values, 95)
    if q95 > 100:
        X = np.log2(X.clip(lower=0) + 1)
        log(fh, f"  {tag}: log2-transformed (95th percentile {q95:.1f})")
    sym = p2s.loc[X.index].values
    mean = X.mean(axis=1).values
    order = np.lexsort((np.arange(len(mean)), -mean))  # highest mean first, ties by original order
    X = X.iloc[order]
    sym = sym[order]
    keep = ~pd.Index(sym).duplicated(keep="first")
    X = X.loc[keep]
    X.index = pd.Index(sym[keep], dtype=object)
    return X


def quantile_normalise(X, fh=None, tag=""):
    """Quantile normalisation (average ranks for ties). Genes with more than 20% missing values are dropped and the
    remaining missing values imputed by the gene median (both logged)."""
    nmiss = X.isna().mean(axis=1)
    drop = nmiss > 0.2
    if drop.any():
        log(fh, f"  {tag}: dropped {int(drop.sum())} genes with >20% missing values")
    X = X.loc[~drop]
    if X.isna().values.any():
        log(fh, f"  {tag}: imputed {int(X.isna().values.sum())} missing values by gene median")
        X = X.apply(lambda r: r.fillna(r.median()), axis=1)
    A = X.values.astype(float)
    mean_sorted = np.sort(A, axis=0).mean(axis=1)
    ranks = pd.DataFrame(A).rank(axis=0, method="average").values
    pos = np.arange(1, A.shape[0] + 1)
    out = np.empty_like(A)
    for j in range(A.shape[1]):
        out[:, j] = np.interp(ranks[:, j], pos, mean_sorted)
    return pd.DataFrame(out, index=pd.Index(X.index, dtype=object), columns=X.columns)


def logcpm_qn(counts, fh=None, tag=""):
    C = counts.astype(float)
    return quantile_normalise(np.log2(C / C.sum(axis=0) * 1e6 + 1), fh, tag)


# ---------------------------------------------------------------- scoring
def gene_z(X, ref_cols):
    mu = X[ref_cols].mean(axis=1)
    sd = X[ref_cols].std(axis=1, ddof=1).clip(lower=SD_FLOOR)
    return X.sub(mu, axis=0).div(sd, axis=0)


def score_module(X, genes_all, hc_cols, donor=None):
    """Return (module z for every sample, leave-one-out z for control samples, genes present) or (None, None, genes)."""
    genes = [g for g in genes_all if g in X.index]
    if len(genes) < MIN_FRAC * len(genes_all):
        return None, None, genes
    hc_cols = list(hc_cols)
    G = X.loc[genes]
    raw = gene_z(G, hc_cols).mean(axis=0)
    z = (raw - raw[hc_cols].mean()) / raw[hc_cols].std(ddof=1)
    groups = {}
    for c in hc_cols:
        groups.setdefault(c if donor is None else donor[c], []).append(c)
    loo = {}
    for _, held in groups.items():
        ref = [c for c in hc_cols if c not in held]
        r = gene_z(G, ref).mean(axis=0)
        mu, sd = r[ref].mean(), r[ref].std(ddof=1)
        for c in held:
            loo[c] = (r[c] - mu) / sd
    return z, pd.Series(loo, dtype=float), genes


# ---------------------------------------------------------------- statistics
def fisher_greater(a, n1, b, n2):
    from scipy.stats import fisher_exact
    return float(fisher_exact([[a, n1 - a], [b, n2 - b]], alternative="greater")[1])


def hedges_g(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n1, n2 = len(x), len(y)
    sp = np.sqrt(((n1 - 1) * x.var(ddof=1) + (n2 - 1) * y.var(ddof=1)) / (n1 + n2 - 2))
    g = (1 - 3 / (4 * (n1 + n2) - 9)) * (x.mean() - y.mean()) / sp
    v = (n1 + n2) / (n1 * n2) + g ** 2 / (2 * (n1 + n2))
    return float(g), float(v)


def dersimonian_laird(gs, vs):
    from scipy.stats import norm
    gs = np.asarray(gs, float)
    vs = np.asarray(vs, float)
    w = 1 / vs
    gf = np.sum(w * gs) / np.sum(w)
    Q = np.sum(w * (gs - gf) ** 2)
    k = len(gs)
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - (k - 1)) / c) if c > 0 else 0.0
    ws = 1 / (vs + tau2)
    g = np.sum(ws * gs) / np.sum(ws)
    se = np.sqrt(1 / np.sum(ws))
    return float(g), float(se), float(2 * norm.sf(abs(g / se))), float(tau2), float(Q)
