"""Shared loaders and statistics for the gc-content-axis analysis.

Every series is read from its public GEO files (series matrix for labels, deposited count table for expression).
Gene identifiers are mapped to current HGNC symbols; each gene's chromosome comes from its HGNC location, and its GC
content from the exons of its MANE Select transcript (01_gene_gc.py).
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC, REPO  # noqa: E402

SLUG = "gc-content-axis"
A = REPO / "analysis" / SLUG
RES = A / "results"
GEO = DATA / SLUG / "geo"
MANE_GTF = DATA / SLUG / "mane" / "MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
HGNC = PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv"
HG38 = PUBLIC / "hg38" / "hg38.fa"

# Gene sets
IFN = ["IFI44L", "IFIT1", "MX1", "ISG15", "RSAD2", "OAS1", "SIGLEC1", "IFI27", "IFIT3", "OAS3", "HERC5", "EPSTI1",
       "LY6E", "XAF1", "USP18"]
STEROID = ["FKBP5", "TSC22D3", "ZBTB16", "PER1", "DUSP1", "KLF9", "DDIT4", "NFKBIA"]
GRANULE = ["MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "CEACAM8", "DEFA3", "DEFA4", "LTF", "CAMP", "LCN2"]
GC_RICH_CHR = {"16", "17", "19", "20", "22"}
AT_RICH_CHR = {"4", "5", "13", "18"}
AUTOSOMES = [str(i) for i in range(1, 23)]

LUPUS = ["GSE326777", "GSE261866", "GSE293224"]
SSC = ["GSE303431", "GSE196070"]
HELDOUT = ["GSE149050", "GSE309422", "GSE153781"]
# Series deposited as FPKM, not counts: they have no library size (load() asserts this list).
FPKM_SERIES = {"GSE153781"}
# One library of each duplicate pair inside a series, removed in the main analysis: GSE261866 sample 1235189
# (sle_pmn13) has deposited counts identical to 1235188 (sle_pmn5) (checked in 03_meta.py); GSE293224 aSLE-UOL-4 is
# treated as a possible repeat sample of aSLE-UOL-3 (a genotype comparison of the reads, not repeated here, places
# them in one person).
DUPLICATES = {"GSE261866": ["1235189"], "GSE293224": ["aSLE-UOL-4"]}
SEED = 20261225


def save_json(obj, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True, default=float, allow_nan=False)
        fh.write("\n")


# ------------------------------------------------------------------ gene annotation
_HG = None


def hgnc():
    global _HG
    if _HG is None:
        h = pd.read_csv(HGNC, sep="\t", dtype=str, usecols=["symbol", "location", "prev_symbol", "entrez_id",
                                                             "ensembl_gene_id", "status"])
        h = h[h["status"] == "Approved"].copy()
        m = h["location"].fillna("").str.extract(r"^(\d+|X|Y)(?=[pqc ]|$)")[0]
        h["chr"] = m
        _HG = h
    return _HG


def ens_to_symbol():
    h = hgnc().dropna(subset=["ensembl_gene_id"])
    return dict(zip(h["ensembl_gene_id"], h["symbol"]))


def entrez_to_symbol():
    h = hgnc().dropna(subset=["entrez_id"])
    return dict(zip(h["entrez_id"].astype(str), h["symbol"]))


def symbol_map():
    """Current symbols map to themselves; a previous symbol maps to the current one if unambiguous."""
    h = hgnc()
    cur = set(h["symbol"])
    prev = {}
    for s, p in zip(h["symbol"], h["prev_symbol"].fillna("")):
        for q in p.split("|"):
            q = q.strip()
            if q and q not in cur:
                prev.setdefault(q, set()).add(s)
    out = {s: s for s in cur}
    out.update({q: next(iter(v)) for q, v in prev.items() if len(v) == 1})
    return out


def symbol_chr():
    h = hgnc().dropna(subset=["chr"])
    return dict(zip(h["symbol"], h["chr"]))


def gene_gc():
    """Exon GC fraction and exon length of each gene's MANE Select transcript (from 01_gene_gc.py), by symbol."""
    g = pd.read_csv(RES / "gene_gc.tsv", sep="\t", dtype={"chr": str})
    return g.set_index("symbol")


def chromosome_gc():
    return pd.read_csv(RES / "chromosome_gc.tsv", sep="\t", dtype={"chr": str}).set_index("chr")["gc"]


# ------------------------------------------------------------------ GEO parsing
def series_matrix(gse):
    """!Sample_* rows of a GEO series matrix as a table, one row per GSM. Characteristics become columns; repeated
    !Sample_description rows are kept as description, description_2, ..."""
    rows, chars = {}, []
    with gzip.open(GEO / f"{gse}_series_matrix.txt.gz", "rt", errors="replace") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            key, *vals = line.rstrip("\n").split("\t")
            vals = [v.strip('"') for v in vals]
            key = key[len("!Sample_"):]
            if key == "characteristics_ch1":
                chars.append(vals)
                continue
            k, i = key, 2
            while k in rows:
                k = f"{key}_{i}"
                i += 1
            rows[k] = vals
    df = pd.DataFrame(rows)
    for ch in chars:
        name = ch[0].split(":", 1)[0].strip().lower()
        df[name] = [c.split(":", 1)[1].strip() if ":" in c else c for c in ch]
    return df


def to_symbols(counts, kind):
    """Re-index a genes x samples table by HGNC symbol (summing genes that map to one symbol)."""
    idx = pd.Index(counts.index.astype(str))
    if kind == "ensembl":
        mp = ens_to_symbol()
        sym = [mp.get(i.split(".")[0]) for i in idx]
    elif kind == "entrez":
        mp = entrez_to_symbol()
        sym = [mp.get(i) for i in idx]
    else:
        mp = symbol_map()
        sym = [mp.get(i) for i in idx]
    c = counts.copy()
    c.index = pd.Index([s if s is not None else "" for s in sym], dtype=object)
    c = c[c.index != ""]
    c = c.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    return c.groupby(level=0).sum().sort_index()


def load(gse):
    """Return (values genes x samples, labels Series 'case'/'ctrl'/other, extra covariates DataFrame, kind).
    kind is 'counts' (raw counts) or 'fpkm'."""
    extra = None
    if gse == "GSE326777":
        c = pd.read_csv(GEO / "GSE326777_gene_counts_matrix.tsv.gz", sep="\t", index_col=0)
        sm = series_matrix(gse)
        sm["lib"] = sm["description"].str.replace("Library name:", "", regex=False).str.strip()
        info = sm["description_2"].str.extract(r"group=([^;]+); donor_id=([^;]+); sex=([^;]+); sample_id=(\d+)")
        info.columns = ["group", "donor", "sex", "sample_id"]
        info.index = sm["lib"]
        info = info.reindex(c.columns)
        assert info["group"].notna().all(), "GSE326777: unmatched count columns"
        lab = info["group"].map({"SLE": "case", "HC": "ctrl", "RA": "RA", "SjS": "SjS"})
        extra = info[["sample_id", "donor", "sex"]].copy()
        c = to_symbols(c, "ensembl")
    elif gse == "GSE261866":
        c = pd.read_csv(GEO / "GSE261866_gene_counts.txt.gz", sep="\t", index_col=0)
        sm = series_matrix(gse).set_index("description")
        sm = sm.reindex(c.columns.astype(str))
        assert sm["disease state"].notna().all(), "GSE261866: unmatched count columns"
        lab = pd.Series(np.where(sm["disease state"].str.contains("lupus"), "case",
                                 np.where(sm["disease state"].str.contains("healthy"), "ctrl", "other")),
                        index=c.columns.astype(str))
        c.columns = c.columns.astype(str)
        extra = pd.DataFrame({"title": sm["title"].values}, index=c.columns)
        c = to_symbols(c, "ensembl")
    elif gse == "GSE293224":
        c = pd.read_csv(GEO / "GSE293224_Grace_counts_raw.csv.gz", index_col=0)
        sm = series_matrix(gse)
        sm["lib"] = sm["description"].str.replace("Library name:", "", regex=False).str.strip()
        sm = sm.set_index("lib").reindex(c.columns)
        assert sm["genotype"].notna().all(), "GSE293224: unmatched count columns"
        # Groups from the characteristics field ("genotype"), not the sample titles (three titles disagree).
        lab = pd.Series(np.where(sm["genotype"].str.contains("SLE"), "case",
                                 np.where(sm["genotype"].str.contains("healthy control"), "ctrl", "other")),
                        index=c.columns)
        extra = pd.DataFrame({"batch_uk": (sm["batch"] == "UK").astype(float).values,
                              "paediatric": sm["genotype"].str.contains("Pediatric").astype(float).values},
                             index=c.columns)
        c = to_symbols(c, "symbol")
    elif gse == "GSE303431":
        c = pd.read_csv(GEO / "GSE303431_raw_counts.csv.gz", index_col=0)
        sm = series_matrix(gse)
        sm["col"] = sm["title"].str.split(",").str[-1].str.strip()
        sm = sm.set_index("col").reindex(c.columns)
        assert sm["title"].notna().all(), "GSE303431: unmatched count columns"
        t = sm["title"].astype(str)
        lab = pd.Series(np.where(t.str.contains("systemic sclerosis"), "case",
                                 np.where(t.str.contains("healthy|control", case=False), "ctrl", "other")),
                        index=c.columns)
        c = to_symbols(c, "ensembl")
    elif gse == "GSE196070":
        raw = pd.read_csv(GEO / "GSE196070_raw_counts_matrix.txt.gz", sep="\t")
        # Map by Entrez Gene ID where given, otherwise by symbol; then index by HGNC symbol
        ez, sm_ = entrez_to_symbol(), symbol_map()
        eid = pd.to_numeric(raw["gene_id"], errors="coerce").astype("Int64").astype(str)
        sym = [ez.get(e) or sm_.get(str(s)) or "" for e, s in zip(eid, raw["symbol"])]
        raw = raw.set_index(pd.Index(sym, dtype=object)).drop(columns=["symbol", "gene_id", "alias", "description"])
        sm = series_matrix(gse)
        sm["col"] = sm["title"].str.extract(r"_(\d+),")[0]
        sm = sm.set_index("col").reindex(raw.columns.astype(str))
        assert sm["disease status"].notna().all(), "GSE196070: unmatched count columns"
        ds = sm["disease status"].astype(str)
        lab = pd.Series(np.where(ds.str.contains("SSc"), "case", np.where(ds.str.contains("Control"), "ctrl", "other")),
                        index=raw.columns.astype(str))
        raw.columns = raw.columns.astype(str)
        extra = pd.DataFrame({"age": pd.to_numeric(sm["age"]).values}, index=raw.columns)
        raw = raw[raw.index != ""].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        c = raw.groupby(level=0).sum().sort_index()
    elif gse == "GSE149050":
        d = pd.read_csv(GEO / "GSE149050_Bulk_Human_RawCounts.txt.gz", sep="\t", index_col=0)
        pmn = [x for x in d.columns if x.endswith("_PMN")]
        # Control T5695 was sequenced twice (T5695 and T5695re); keep one library per person.
        pmn = [x for x in pmn if "T5695re" not in x]
        grp = pd.Series(["ctrl" if "_HC_" in x else "case" for x in pmn], index=pmn)
        extra = pd.DataFrame({"ifn_class": ["HC" if "_HC_" in x else ("IFNpos" if "_IFNpos_" in x else "IFNneg")
                                            for x in pmn]}, index=pmn)
        lab = grp
        c = to_symbols(d[pmn], "symbol")
    elif gse == "GSE309422":
        c = pd.read_csv(GEO / "GSE309422_SLE-2025-mRNA-counts.csv.gz", index_col=0)
        sm = series_matrix(gse)
        sm["col"] = sm["description_2"].str.strip()
        sm = sm.set_index("col").reindex(c.columns)
        assert sm["genotype"].notna().all(), "GSE309422: unmatched count columns"
        lab = pd.Series(np.where(sm["genotype"] == "SLE", "case",
                                 np.where(sm["genotype"].str.contains("Healthy"), "ctrl", "other")), index=c.columns)
        c = to_symbols(c, "symbol")
    elif gse == "GSE153781":
        d = pd.read_csv(GEO / "GSE153781_mRNA_FPKM.txt.gz", sep="\t")
        d = d.drop(columns=["Transcript_id", "Official_Symbol", "Gene_type"]).groupby("Gene_id").sum()
        sm = series_matrix(gse).set_index("title").reindex(d.columns)
        assert sm["disease state"].notna().all(), "GSE153781: unmatched columns"
        lab = pd.Series(np.where(sm["disease state"].str.contains("Lupus"), "case", "ctrl"), index=d.columns)
        c = to_symbols(d, "ensembl")
        assert gse in FPKM_SERIES, gse
        return c, lab, extra, "fpkm"
    else:
        raise ValueError(gse)
    assert gse not in FPKM_SERIES, gse
    if extra is not None:
        extra = extra.reindex(c.columns)
    return c, lab.reindex(c.columns), extra, "counts"


def log_expr(values, kind):
    if kind == "fpkm":
        return np.log2(values + 1.0)
    lib = values.sum(axis=0)
    if (lib <= 0).any():
        raise ValueError("empty library")
    return np.log2(values.div(lib, axis=1) * 1e6 + 1.0)


def design(gse, include=("case", "ctrl"), drop_duplicates=True):
    """Log expression, group vector (1 = case) and extras for the chosen samples."""
    v, lab, extra, kind = load(gse)
    drop = DUPLICATES.get(gse, []) if drop_duplicates else []
    keep = [s for s in v.columns if lab[s] in include and s not in drop]
    L = log_expr(v, kind)[keep]
    g = (lab[keep] == "case").astype(float).values
    ex = extra.loc[keep] if extra is not None else None
    return L, g, ex, v[keep], lab[keep]


# ------------------------------------------------------------------ per-sample scores
def module_z(L, genes, ref_mask):
    """Mean per-gene z score over a gene set, standardised on the reference samples (controls)."""
    Z = []
    for gname in genes:
        if gname not in L.index:
            continue
        x = L.loc[gname].values.astype(float)
        r = x[ref_mask]
        sd = r.std(ddof=1)
        if np.isfinite(sd) and sd > 1e-12:
            Z.append((x - r.mean()) / sd)
    if not Z:
        raise ValueError("no gene of the set is expressed")
    return np.mean(Z, axis=0)


def chr_gc_score(L, chrmap, min_mean=2.0):
    """Mean log2 expression of genes on GC-rich chromosomes minus that of genes on AT-rich chromosomes."""
    e = L[L.mean(axis=1) > min_mean]
    ch = e.index.map(lambda s: chrmap.get(s))
    hi = e[np.isin(ch, list(GC_RICH_CHR))]
    lo = e[np.isin(ch, list(AT_RICH_CHR))]
    return (hi.mean(axis=0) - lo.mean(axis=0)).values


def gc_slope(L, gc, min_mean=2.0):
    """Per-sample slope of within-chromosome expression deviation on within-chromosome exon GC (autosomal genes)."""
    e = L[L.mean(axis=1) > min_mean]
    e = e.loc[[s for s in e.index if s in gc.index and gc.at[s, "chr"] in AUTOSOMES]]
    G = gc.loc[e.index]
    dev = e.sub(e.mean(axis=1), axis=0)
    ch = G["chr"].values
    dev_w = dev - dev.groupby(ch).transform("mean")
    x = (G["exon_gc"] - G.groupby("chr")["exon_gc"].transform("mean")).values
    x = x - x.mean()
    return (dev_w.values * x[:, None]).sum(axis=0) / (x ** 2).sum()


def hedges_g(x1, x0):
    x1, x0 = np.asarray(x1, float), np.asarray(x0, float)
    n1, n0 = len(x1), len(x0)
    sp = np.sqrt(((n1 - 1) * x1.var(ddof=1) + (n0 - 1) * x0.var(ddof=1)) / (n1 + n0 - 2))
    j = 1 - 3 / (4 * (n1 + n0 - 2) - 1)
    g = (x1.mean() - x0.mean()) / sp * j
    se = np.sqrt((n1 + n0) / (n1 * n0) + g ** 2 / (2 * (n1 + n0)))
    p = stats.mannwhitneyu(x1, x0, alternative="two-sided").pvalue
    return float(g), float(se), float(p)


# ------------------------------------------------------------------ per-gene models
def ols_genes(Y, g, C=None):
    """Least squares of each gene (rows of Y, standardised to unit SD) on [1, g, C]. Returns beta, se, t, p, dof."""
    cols = [np.ones(len(g)), g]
    if C is not None and C.shape[1]:
        keep = C.std(axis=0) > 1e-10
        cols += [C[:, keep]]
    X = np.column_stack(cols)
    dof = X.shape[0] - np.linalg.matrix_rank(X)
    sd = Y.std(axis=1, ddof=1)
    ok = sd > 1e-12
    Ys = Y[ok] / sd[ok, None]
    XtXi = np.linalg.pinv(X.T @ X)
    B = Ys @ X @ XtXi.T
    R = Ys - B @ X.T
    s2 = (R ** 2).sum(axis=1) / dof
    se = np.sqrt(s2 * XtXi[1, 1])
    t = B[:, 1] / se
    p = 2 * stats.t.sf(np.abs(t), dof)
    out = np.full((Y.shape[0], 4), np.nan)
    out[ok] = np.column_stack([B[:, 1], se, t, p])
    return out, dof


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    m = len(p)
    q = p[o] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    r = np.empty(m)
    r[o] = np.minimum(q, 1)
    return r


def dersimonian_laird(B, S):
    w = 1 / S ** 2
    fe = (w * B).sum(1) / w.sum(1)
    Q = (w * (B - fe[:, None]) ** 2).sum(1)
    k = B.shape[1]
    Cc = w.sum(1) - (w ** 2).sum(1) / w.sum(1)
    tau2 = np.maximum(0, (Q - (k - 1)) / Cc)
    I2 = np.where(Q > 0, np.maximum(0, 100 * (Q - (k - 1)) / np.where(Q > 0, Q, 1)), 0)
    wr = 1 / (S ** 2 + tau2[:, None])
    re = (wr * B).sum(1) / wr.sum(1)
    se = np.sqrt(1 / wr.sum(1))
    return re, se, 2 * stats.norm.sf(np.abs(re / se)), I2


def within_chr_rho(eff, gc):
    """Spearman correlation of per-gene effects with exon GC after removing each chromosome's mean of both
    (autosomal genes with a MANE Select GC value)."""
    d = pd.DataFrame({"eff": eff}).join(gc[["exon_gc", "chr"]], how="inner").dropna()
    d = d[d["chr"].isin(AUTOSOMES)]
    e = d["eff"] - d.groupby("chr")["eff"].transform("mean")
    x = d["exon_gc"] - d.groupby("chr")["exon_gc"].transform("mean")
    r, p = stats.spearmanr(e, x)
    return float(r), float(p), int(len(d))
