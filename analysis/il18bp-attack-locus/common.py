"""Shared helpers for the il18bp-attack-locus analysis: paths, 10x loading, cell gates, pseudobulks."""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "il18bp-attack-locus"
A = REPO / "analysis" / SLUG
DL = DATA / SLUG
RES = A / "results"
RES.mkdir(parents=True, exist_ok=True)

# Cell QC and beta-cell gate
QC_MAIN = dict(min_umi=1000, min_genes=500, max_mito=0.25)
QC_LOOSE = dict(min_umi=500, min_genes=200, max_mito=0.25)  # the gate of the sibling GBP1 analysis (sensitivity)
INS_SHARE = 0.02
# five immune transcripts that define "clean" beta cells and the ambient-RNA expectation
AMBIENT_MARKERS = ["CD52", "CORO1A", "LAPTM5", "CCL5", "NKG7"]


def read_10x(prefix, sep="_"):
    """Return (features DataFrame [id, name, type], genes x cells CSC matrix) for a 10x triplet with the given prefix."""
    feats = pd.read_csv(f"{prefix}{sep}features.tsv.gz", sep="\t", header=None)
    M = scipy.io.mmread(f"{prefix}{sep}matrix.mtx.gz").tocsc()
    if M.shape[0] != len(feats):
        raise SystemExit(f"{prefix}: matrix has {M.shape[0]} rows but {len(feats)} features")
    return feats, M


class Cells:
    """A genes x cells count matrix with gene-symbol lookups and per-cell QC."""

    def __init__(self, M, names, qc=QC_MAIN):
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
        self.qc = (self.tot >= qc["min_umi"]) & (self.ngenes >= qc["min_genes"]) & (self.mito < qc["max_mito"])
        self._cache = {}

    def g(self, name):
        if name not in self._cache:
            rows = self.idx.get(name, [])
            if not rows:
                raise KeyError(f"gene {name} not in matrix")
            self._cache[name] = np.asarray(self.Mr[rows, :].sum(axis=0)).ravel().astype(float)
        return self._cache[name]

    def share(self, name):
        return self.g(name) / np.maximum(self.tot, 1)

    def beta(self):
        ins, gcg, sst = self.g("INS"), self.g("GCG"), self.g("SST")
        return (self.qc & (self.share("INS") >= INS_SHARE) & (ins > gcg) & (ins > sst) & (self.g("PTPRC") == 0)
                & (self.g("CD3E") == 0))

    def alpha(self):
        ins, gcg, sst = self.g("INS"), self.g("GCG"), self.g("SST")
        return self.qc & (self.share("GCG") >= INS_SHARE) & (gcg > ins) & (gcg > sst) & (self.g("PTPRC") == 0)

    def ambient_reads(self):
        return sum(self.g(m) for m in AMBIENT_MARKERS)

    def pseudobulk(self, mask):
        """Summed counts per gene symbol (duplicate symbols summed) over the cells in mask."""
        v = np.asarray(self.M[:, np.where(mask)[0]].sum(axis=1)).ravel().astype(float)
        return pd.Series(v, index=self.names).groupby(level=0).sum()

    def summary(self, mask, genes):
        """UMIs, CPM and fraction of positive cells for selected genes over the cells in mask."""
        n = int(mask.sum())
        tot = float(self.tot[mask].sum())
        r = dict(n_cells=n, umis=tot)
        for gname in genes:
            v = self.g(gname)[mask]
            r[f"{gname}_umi"] = float(v.sum())
            r[f"{gname}_cpm"] = float(v.sum() / tot * 1e6) if tot > 0 else np.nan
            r[f"{gname}_pos"] = float((v > 0).mean()) if n else np.nan
        return r


def series_titles(path):
    """GSM accession -> sample title, and GSM -> characteristics dict, from a GEO series matrix."""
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
