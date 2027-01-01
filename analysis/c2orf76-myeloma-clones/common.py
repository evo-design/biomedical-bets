"""Shared paths, constants and statistics for the c2orf76-myeloma-clones analysis.

The unit of every comparison is the marrow (donor). Within a marrow, clonal and normal plasma cells are pooled
separately and compared with a Mantel-Haenszel rate ratio whose offsets are the housekeeping (GAPDH + ACTB + PPIA) or
non-immunoglobulin UMIs of each compartment, so that sequencing depth and immunoglobulin load cancel.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC  # noqa: E402,F401

SLUG = "c2orf76-myeloma-clones"
A = REPO / "analysis" / SLUG
RES = A / "results"
DL = DATA / SLUG
GEO = DL / "geo"
WORK = DL / "work"          # per-cohort plasma-cell matrices and per-cell panels (large, not committed)
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"

# immunoglobulin V/D/J/C segments and heavy-chain constants, excluded from the non-immunoglobulin denominator
IG = re.compile(r"^(IGH[VDJ]|IGHA[12]?$|IGHG[1-4P]?$|IGHM$|IGHE$|IGHD$|IGK[VJC]|IGL[VJC]|IGLL)")
HK = ["GAPDH", "ACTB", "PPIA"]
TARGET = "C2orf76"
# controls: CD27, CD19 and CD81 are lost by clonal plasma cells; KIT and CCND1 are gained by many clones
PANEL = ["C2orf76", "CD27", "CD19", "CD81", "PTPRC", "NCAM1", "KIT", "CCND1", "MKI67", "TOP2A", "GAPDH", "PPIA", "ACTB"]
MAT = ["CD19", "CD27", "CD81", "PTPRC"]     # markers of less mature (and normal) plasma cells
COHORTS = ["GSE193531", "GSE232988", "GSE293872"]
SEED = 10
NBOOT = 4000

# approximate hg38 centromere midpoints (Mb), from the UCSC cytoBand "acen" bands
CEN = {"chr1": 123.4, "chr2": 93.9, "chr3": 90.9, "chr4": 50.0, "chr5": 48.8, "chr6": 59.8, "chr7": 60.1, "chr8": 45.2,
       "chr9": 43.0, "chr10": 39.8, "chr11": 53.4, "chr12": 35.5, "chr13": 17.7, "chr14": 17.2, "chr15": 19.0,
       "chr16": 36.8, "chr17": 25.1, "chr18": 18.5, "chr19": 26.2, "chr20": 28.1, "chr21": 12.0, "chr22": 15.0,
       "chrX": 60.6}


def is_ig(genes):
    return np.array([bool(IG.match(str(g))) for g in genes])


def auc(x, y):
    """P(x > y) + 0.5 P(x = y)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if len(x) == 0 or len(y) == 0:
        return np.nan
    r = stats.rankdata(np.concatenate([x, y]))
    return (r[:len(x)].sum() - len(x) * (len(x) + 1) / 2) / (len(x) * len(y))


def mh(c, n, a, b):
    """Mantel-Haenszel rate ratio of compartment c over n across marrows, with offsets a (for c) and b (for n).
    Returns the ratio, a one-sided score-test P (ratio > 1, pooled counts, ignores overdispersion), and the expected
    and observed UMIs of the normal compartment under the null."""
    c, n, a, b = [np.asarray(v, float) for v in (c, n, a, b)]
    T = a + b
    num = (c * b / T).sum()
    den = (n * a / T).sum()
    rr = num / den if den > 0 else np.inf
    p = a / T
    m = c + n
    e = (m * p).sum()
    v = (m * p * (1 - p)).sum()
    z = (c.sum() - e) / np.sqrt(v) if v > 0 else np.nan
    return rr, (float(stats.norm.sf(z)) if np.isfinite(z) else np.nan), float((m * (1 - p)).sum()), float(n.sum())


def boot(c, n, a, b, B=NBOOT, seed=SEED):
    """95% interval of the MH rate ratio from resampling marrows."""
    rng = np.random.default_rng(seed)
    c, n, a, b = [np.asarray(v, float) for v in (c, n, a, b)]
    k = len(c)
    idx = rng.integers(0, k, size=(B, k))
    T = a + b
    num = (c * b / T)[idx].sum(1)
    den = (n * a / T)[idx].sum(1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = num / den
    out = out[np.isfinite(out) & (out > 0)]
    return tuple(np.percentile(out, [2.5, 97.5])) if len(out) else (np.nan, np.nan)


def sign(d):
    """Counts of positive and negative differences, two- and one-sided (greater) sign-test P."""
    d = np.asarray(d, float)
    hi = int((d > 0).sum())
    lo = int((d < 0).sum())
    if hi + lo == 0:
        return hi, lo, np.nan, np.nan
    return hi, lo, stats.binomtest(hi, hi + lo, 0.5).pvalue, stats.binomtest(hi, hi + lo, 0.5, alternative="greater").pvalue


def gene_positions():
    """Gene symbol -> chromosome, start and arm (GENCODE v44 'gene' records on chr1-22 and X; first record per name)."""
    import gzip
    rows = []
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene":
                continue
            m = re.search(r'gene_name "([^"]+)"', f[8])
            rows.append((m.group(1), f[0], int(f[3])))
    g = pd.DataFrame(rows, columns=["gene", "chr", "start"]).drop_duplicates("gene")
    g = g[g.chr.isin(CEN.keys())].copy()
    g["arm"] = g.chr.str.replace("chr", "") + np.where(g.start / 1e6 < g.chr.map(CEN), "p", "q")
    return g.set_index("gene")


def load_cohort(name):
    """Plasma-cell matrix (cells x genes, CSR of UMIs), gene symbols and per-cell labels written by 01_extract.py."""
    import scipy.sparse as sp
    X = sp.load_npz(WORK / f"{name}_pcs.npz").tocsr()
    genes = pd.read_csv(WORK / f"{name}_genes.tsv", sep="\t").gene.astype(str).to_numpy()
    cells = pd.read_csv(WORK / f"{name}_cells.tsv.gz", sep="\t", dtype={"donor": str, "stage": str, "state": str})
    assert X.shape == (len(cells), len(genes)), (name, X.shape, len(cells), len(genes))
    return X, genes, cells
