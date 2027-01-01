"""Loading and partial rank correlation helpers for tumor and cell-line proteomes with matched RNA.

Data: CPTAC pan-cancer harmonized BCM proteome and Broad RNA-seq (ten tumor cohorts, adjacent normal tissue), the
CCLE TMT proteome, and the ProCan-DepMapSanger DIA proteome with DepMap 24Q4 RNA and copy number.

Conventions (shared by every step):
- CPTAC RNA is RSEM TPM of MANE Select genes; a transcript is tested where TPM > 0.1 in at least 60% of samples.
  Cell-line RNA is DepMap log2(TPM + 1); a transcript is tested where it exceeds log2(1.1) in at least 60% of lines.
- CPTAC covariates: 3 RNA and 3 protein components (top eigenvectors of percentile-ranked, column-normalized
  matrices; missing ranks set to 0.5) from transcripts passing the filter and proteins measured in at least 70%.
- Cell-line covariates: lineage (and CCLE ten-plex) indicators plus 10 protein components (z-scored proteins,
  missing set to 0, computed over every sample of the proteome); one line per patient; ProCan excludes patients
  already in the CCLE proteome.
- Partial Spearman: complete cases, every variable rank-transformed, both variables residualized on an intercept,
  the covariates, and the ranked adjustment variables, then correlated.
"""
import gzip
import re
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from common import DL, PREP

COHORTS = ["BRCA", "CCRCC", "COAD", "GBM", "HNSCC", "LSCC", "LUAD", "OV", "PDAC", "UCEC"]
NORMALS = ["CCRCC", "COAD", "HNSCC", "LSCC", "LUAD", "OV", "PDAC", "UCEC"]
PROT_ZIP = DL / "pdc" / "Proteome_BCM_GENCODE_v34_harmonized_v1.zip"
RNA_ZIP = DL / "pdc" / "RNA_Broad_v1.zip"
CPTAC_RNA_MIN = 0.1
LINE_RNA_MIN = float(np.log2(1.1))


# ------------------------------------------------------------------------------------------------ references
def hgnc():
    return pd.read_table(DL / "ref" / "hgnc_complete_set.txt.gz", low_memory=False,
                         usecols=["symbol", "location", "ensembl_gene_id", "uniprot_ids", "locus_group"])


def ens_to_symbol():
    """Ensembl gene id -> HGNC symbol, for Ensembl ids that occur once in HGNC."""
    h = hgnc().dropna(subset=["ensembl_gene_id"])
    h = h.drop_duplicates("ensembl_gene_id", keep=False)
    return dict(zip(h.ensembl_gene_id, h.symbol))


def uniprot_to_symbol():
    h = hgnc().dropna(subset=["uniprot_ids"])
    out = {}
    for s, u in zip(h.symbol, h.uniprot_ids):
        for acc in str(u).split("|"):
            out.setdefault(acc, s)
    return out


def chromosome_arm(location):
    if not isinstance(location, str):
        return None
    m = re.match(r"^([0-9]+|X|Y)([pq])", location)
    return m.group(1) + m.group(2) if m else None


def arm_map():
    h = hgnc().dropna(subset=["location"]).drop_duplicates("symbol")
    return h.set_index("symbol").location.map(chromosome_arm)


def mane_ens_to_symbol():
    m = pd.read_table(DL / "ref" / "MANE.GRCh38.v1.5.summary.txt.gz")
    m = m[m.MANE_status == "MANE Select"]
    return dict(zip(m.Ensembl_Gene.str.split(".").str[0], m.symbol))


# ------------------------------------------------------------------------------------------------ CPTAC prep
def cptac_samples(kind):
    """RNA samples of one tissue type: tissue (cohort), id (case), sample_id (RNA column)."""
    with zipfile.ZipFile(RNA_ZIP) as z:
        x = pd.read_table(z.open("RNA_Broad_v1/sample_descriptions.tsv.gz"), compression="gzip")
    x = x[x.tissue_type == kind].copy()
    x["tissue"] = x.cohort.str.split("-").str[0].replace({"Colon": "COAD", "Ovary": "OV"})
    x["id"] = x.GDC_id.astype(str).str.replace(r"^(C3[LN]-\d+)-\d+$", r"\1", regex=True)
    # a case sequenced twice (plain and poly(A) libraries): keep the plain cohort's library
    x = x.sort_values(["cohort", "sample_id"]).drop_duplicates(["tissue", "id"])
    return x[["tissue", "id", "sample_id", "cohort"]].reset_index(drop=True)


def read_cptac_protein(cohort, kind):
    names = ens_to_symbol()
    member = (f"Proteome_BCM_GENCODE_v34_harmonized_v1/{cohort}_proteomics_gene_abundance_log2_reference_"
              f"intensity_normalized_{kind}.txt")
    with zipfile.ZipFile(PROT_ZIP) as z:
        b = pd.read_table(z.open(member), index_col=0)
    b.index = [names.get(j.split(".")[0], j) for j in b.index]
    b = b[~b.index.duplicated(keep=False)]
    b = b.loc[:, ~b.columns.duplicated()]
    return b.T


def read_cptac_rna(sample_ids):
    """TPM of MANE Select genes for the requested RNA columns (samples x symbols)."""
    lookup = mane_ens_to_symbol()
    want = set(sample_ids)
    rows = {}
    with zipfile.ZipFile(RNA_ZIP) as z, gzip.open(z.open("RNA_Broad_v1/ALL.rsem_genes_tpm.txt.gz"), "rt") as f:
        header = next(f).rstrip("\r\n").split("\t")[2:]
        cols = [i for i, s in enumerate(header) if s in want]
        names = [header[i] for i in cols]
        for line in f:
            gid, rest = line.split("\t", 1)
            sym = lookup.get(gid.split(".")[0])
            if sym is None:
                continue
            v = rest.rstrip("\r\n").split("\t")[1:]
            rows[sym] = np.asarray([v[i] for i in cols], dtype=float)
    return pd.DataFrame(rows, index=names)


# ------------------------------------------------------------------------------------------------ loaders
def cptac_cohort(cohort, kind="Tumor"):
    """(RNA TPM, protein) for one cohort, both indexed by case id in the same order."""
    r = pd.read_parquet(PREP / f"cptac_{kind}_{cohort}_rna.parquet")
    p = pd.read_parquet(PREP / f"cptac_{kind}_{cohort}_prot.parquet")
    assert r.index.equals(p.index)
    return r, p


def unit_columns(x):
    x = x - x.mean(0)
    return x / np.maximum(1e-8, np.linalg.norm(x, axis=0))


def rank_components(df, k):
    y = unit_columns(np.nan_to_num(df.rank(pct=True).to_numpy(), nan=0.5))
    return np.linalg.eigh(y @ y.T)[1][:, -k:]


def cptac_filters(r, p):
    rf = r.loc[:, (r.gt(CPTAC_RNA_MIN).mean() >= 0.6) & r.notna().all()]
    pf = p.loc[:, p.notna().mean() >= 0.7]
    return rf, pf


def cptac_covariates(r, p):
    rf, pf = cptac_filters(r, p)
    return np.column_stack([rank_components(rf, 3), rank_components(pf, 3)])


def lines_panel(name):
    """(meta, RNA log2(TPM+1), protein, covariates) for 'CCLE' or 'ProCan', rows aligned by ModelID."""
    meta = pd.read_parquet(PREP / f"lines_{name}_meta.parquet")
    prot = pd.read_parquet(PREP / f"lines_{name}_prot.parquet")
    rna = pd.read_parquet(PREP / "depmap_rna.parquet").loc[meta.index]
    cat = ["lineage"] + (["batch"] if name == "CCLE" else [])
    X = np.column_stack([pd.get_dummies(meta[cat], dtype=float).values,
                         meta[[f"pc{i}" for i in range(1, 11)]].values])
    return meta, rna, prot.loc[meta.index], X


# ------------------------------------------------------------------------------------------------ statistics
def residualize(M, C):
    """Residuals of the columns of M after least squares on [1, C] (rank-deficient C allowed)."""
    A = np.column_stack([np.ones(len(M)), C]) if C is not None and np.size(C) else np.ones((len(M), 1))
    Q, s, _ = np.linalg.svd(A, full_matrices=False)
    Q = Q[:, s > 1e-8 * s.max()]
    return M - Q @ (Q.T @ M)


def pcor(y, x, adjust=(), C=None, min_n=25):
    """Partial Spearman of y and x given ranked adjustment vectors and unranked covariates C (complete cases).
    Returns (n, rho)."""
    d = np.column_stack([np.asarray(y, float), np.asarray(x, float)] + [np.asarray(a, float) for a in adjust])
    ok = np.isfinite(d).all(1)
    if C is not None:
        ok &= np.isfinite(C).all(1)
    if ok.sum() < min_n:
        return int(ok.sum()), np.nan
    r = rankdata(d[ok], axis=0)
    cov = [] if C is None else [C[ok]]
    if r.shape[1] > 2:
        cov.append(r[:, 2:])
    e = residualize(r[:, :2], np.column_stack(cov) if cov else None)
    return int(ok.sum()), float(np.corrcoef(e.T)[0, 1])


def scan_rna(prot, own_rna, rna, X, rna_min, exclude=()):
    """Partial Spearman of one protein with every expressed RNA, adjusting for the protein's own RNA (ranked) and X.
    Returns (Series of rho indexed by RNA, n samples)."""
    ok = np.isfinite(np.asarray(prot, float)) & np.isfinite(np.asarray(own_rna, float))
    tr = rna.loc[ok]
    tr = tr.loc[:, (tr.gt(rna_min).mean() >= 0.6) & tr.notna().all()]
    tr = tr.drop(columns=[c for c in exclude if c in tr.columns])
    A = np.column_stack([X[ok], rankdata(np.asarray(own_rna, float)[ok])])
    y = rankdata(np.column_stack([np.asarray(prot, float)[ok], tr.values]), axis=0)
    e = residualize(y, A)
    e = e / np.maximum(1e-12, np.linalg.norm(e, axis=0))
    return pd.Series(e[:, 0] @ e[:, 1:], index=tr.columns), int(ok.sum())


def scan_proteins(src_rna, prot, rna, X, min_cov=0.7, min_n=30, exclude=()):
    """For one RNA, partial Spearman with every protein measured in >= min_cov of samples, each adjusted for that
    protein's own RNA (ranked) and X."""
    out = {}
    pm = prot.loc[:, prot.notna().mean() >= min_cov]
    src = np.asarray(src_rna, float)
    for g in pm.columns:
        if g not in rna.columns or g in exclude:
            continue
        n, r = pcor(pm[g].values, src, [rna[g].values], X, min_n=min_n)
        if np.isfinite(r):
            out[g] = r
    return pd.Series(out, dtype=float)


def rank_of(series, gene, descending=True):
    s = series.dropna().sort_values(ascending=not descending, kind="mergesort")
    return int(s.index.get_loc(gene)) + 1, len(s)
