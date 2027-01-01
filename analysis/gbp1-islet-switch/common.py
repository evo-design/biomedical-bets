"""Shared helpers for the gbp1-islet-switch analysis: paths, 10x loading, the beta-cell gate, pseudobulks."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "gbp1-islet-switch"
A = REPO / "analysis" / SLUG
DL = DATA / SLUG
RES = A / "results"
RES.mkdir(parents=True, exist_ok=True)

# QC and beta-cell gate
MIN_UMI, MIN_GENES, MAX_MITO, INS_SHARE = 500, 200, 0.25, 0.02
# immune transcripts used for the ambient-RNA expectation in grafts
IMMUNE_MARKERS = ["PTPRC", "CD52", "CORO1A", "LAPTM5", "CCL5", "NKG7"]
KEY = ["GBP1", "CD274", "PSMB9", "BST2", "STAT1", "IRF1", "CXCL10", "HLA-E", "IL18BP", "GBP5", "INS", "GCG", "SST",
       "PTPRC", "CD3E", "HSPA5", "DDIT3", "GAPDH", "ACTB"]


def read_10x(prefix, sep="_"):
    """Return (features DataFrame [id, name, type], genes x cells CSC matrix) for a 10x triplet with the given prefix."""
    feats = pd.read_csv(f"{prefix}{sep}features.tsv.gz", sep="\t", header=None)
    M = scipy.io.mmread(f"{prefix}{sep}matrix.mtx.gz").tocsc()
    if M.shape[0] != len(feats):
        raise SystemExit(f"{prefix}: matrix has {M.shape[0]} rows but {len(feats)} features")
    return feats, M


class Cells:
    """A genes x cells count matrix with gene-symbol lookups and per-cell QC."""

    def __init__(self, M, names):
        self.M = sp.csc_matrix(M)
        self.Mr = self.M.tocsr()
        self.names = np.asarray(names).astype(str)
        self.idx = {}
        for i, n in enumerate(self.names):
            self.idx.setdefault(n, []).append(i)
        self.tot = np.asarray(self.M.sum(axis=0)).ravel().astype(float)
        self.ngenes = np.diff(self.M.indptr)
        mt = np.where([n.startswith("MT-") for n in self.names])[0]
        self.mito = np.asarray(self.Mr[mt, :].sum(axis=0)).ravel() / np.maximum(self.tot, 1)
        self.qc = (self.tot >= MIN_UMI) & (self.ngenes >= MIN_GENES) & (self.mito < MAX_MITO)

    def g(self, name):
        rows = self.idx.get(name, [])
        if not rows:
            raise KeyError(f"gene {name} not in matrix")
        return np.asarray(self.Mr[rows, :].sum(axis=0)).ravel().astype(float)

    def beta(self):
        ins, gcg, sst = self.g("INS"), self.g("GCG"), self.g("SST")
        return (self.qc & (ins >= INS_SHARE * self.tot) & (ins > gcg) & (ins > sst) & (self.g("PTPRC") == 0)
                & (self.g("CD3E") == 0))

    def immune_reads(self):
        return sum(self.g(m) for m in IMMUNE_MARKERS)

    def pseudobulk(self, mask):
        """Summed counts per gene symbol (duplicate symbols summed) over the cells in mask."""
        v = np.asarray(self.M[:, np.where(mask)[0]].sum(axis=1)).ravel().astype(float)
        return pd.Series(v, index=self.names).groupby(level=0).sum()


def cpm(s):
    t = s.sum()
    return s / t * 1e6 if t > 0 else s * np.nan


def series_matrix(path):
    """Sample table from a GEO series matrix: geo_accession, title, and one column per characteristics key."""
    rows = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!Sample_"):
                k = line.split("\t")[0][len("!Sample_"):]
                v = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                rows.setdefault(k, []).append(v)
    out = pd.DataFrame({"gsm": rows["geo_accession"][0], "title": rows["title"][0]})
    for vals in rows.get("characteristics_ch1", []):
        for i, v in enumerate(vals):
            if ": " in v:
                key, val = v.split(": ", 1)
                out.loc[i, key.strip()] = val.strip()
    return out


def log(*a):
    print(*a, flush=True)
