"""Per-nucleus counts of DRD1, DRD2, RXFP1, CASZ1 and a few markers, with labels and depth, from three public human
striatal snRNA-seq datasets.

Outputs (DATA/dual-receptor-nuclei/work):
  cells_GSE225158.tsv.gz   every nucleus, author labels (celltype1, celltype2), case, region, nCount_RNA
  cells_GSE293075.tsv.gz   every nucleus, author annotation (newannot), doublet status, sample metadata
  cells_GSE161045.tsv.gz   every barcode of the 12 per-sample matrices, genes detected, total counts, mitochondrial share
Usage: python 01_extract.py [GSE225158 GSE293075 GSE161045]
"""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "dual-receptor-nuclei" / "dl" / "geo"
OUT = DATA / "dual-receptor-nuclei" / "work"
OUT.mkdir(parents=True, exist_ok=True)
GENES = ["DRD1", "DRD2", "RXFP1", "CASZ1", "PPP1R1B", "DRD3", "OTOF"]
XU_GENES = ["DRD1", "DRD2", "RXFP1", "CASZ1", "PPP1R1B", "PDE10A", "RGS9", "GAD1", "GAD2", "SLC32A1", "TAC1", "PENK"]


def strings(g):
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]], dtype=object)
        codes = g["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
    return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]], dtype=object)


def gse225158():
    with h5py.File(DL / "GSE225158_BU_OUD_Striatum_refined_all_SeuratObj_N22.h5ad", "r") as f:
        obs = pd.DataFrame({k: strings(f["obs"][k]) for k in ["celltype1", "celltype2", "celltype3", "ID", "Region"]})
        obs["Case"] = f["obs"]["Case"][:]
        obs["nCount_RNA"] = f["obs"]["nCount_RNA"][:]
        feats = list(strings(f["raw/var/features"]))
        cols = np.array([feats.index(g) for g in GENES])
        lut = -np.ones(len(feats), int)
        lut[cols] = np.arange(len(GENES))
        X = f["raw/X"]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        M = np.zeros((n, len(GENES)))
        step = 5000
        for s in range(0, n, step):
            e = min(n, s + step)
            a, b = indptr[s], indptr[e]
            ind, dat = X["indices"][a:b], X["data"][a:b]
            rows = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
            k = lut[ind] >= 0
            M[rows[k], lut[ind[k]]] = dat[k]
    assert np.allclose(M, np.round(M)), "raw/X should hold integer counts"
    for j, g in enumerate(GENES):
        obs[g] = M[:, j].round().astype(int)
    obs.to_csv(OUT / "cells_GSE225158.tsv.gz", sep="\t", index=False)
    print("GSE225158", obs.shape, flush=True)


def gse293075():
    p = str(DL / "GSE293075_human_caudate_putamen_")
    names = pd.read_csv(p + "features.tsv.gz", sep="\t", header=None)[1].astype(str).to_numpy()
    bc = pd.read_csv(p + "barcodes.tsv.gz", sep="\t", header=None)[0]
    meta = pd.read_csv(p + "metadata.tsv.gz", sep="\t", index_col=0)
    want = {}
    for g in GENES:
        hit = np.where(names == g)[0]
        if len(hit) != 1:
            print("WARNING: feature name not unique or absent in GSE293075:", g, hit, flush=True)
        if len(hit):
            want[g] = hit[0] + 1          # first match, 1-based matrix row
    remap = -np.ones(len(names) + 1, int)
    for j, r in enumerate(want.values()):
        remap[r] = j
    trip = []
    with gzip.open(p + "matrix.mtx.gz", "rt") as fh:
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        G, C, NNZ = map(int, line.split())
        assert G == len(names) and C == len(bc)
        seen = 0
        for ch in pd.read_csv(fh, sep=" ", header=None, names=["g", "c", "v"], dtype=np.int64, chunksize=40_000_000):
            g = ch.g.to_numpy()
            k = remap[g] >= 0
            trip.append(np.stack([remap[g[k]], ch.c.to_numpy()[k] - 1, ch.v.to_numpy()[k]], axis=1))
            seen += len(ch)
        assert seen == NNZ
    tr = np.concatenate(trip)
    P = sparse.csr_matrix((tr[:, 2], (tr[:, 1], tr[:, 0])), shape=(len(bc), len(want))).toarray()
    out = pd.DataFrame(P.astype(int), columns=list(want), index=bc.to_numpy())
    out = out.join(meta[["orig.ident", "nCount_RNA", "nFeature_RNA", "Brain_Region", "Age", "PMI", "Sex", "Race",
                         "doublet_status", "newannot"]], how="left")
    assert out.newannot.notna().all()
    out.index.name = "barcode"
    out.reset_index().to_csv(OUT / "cells_GSE293075.tsv.gz", sep="\t", index=False)
    print("GSE293075", out.shape, flush=True)


def gse161045():
    rows = []
    with tarfile.open(DL / "GSE161045_RAW.tar") as t:
        samples = sorted(set(n.rsplit("_", 1)[0] for n in t.getnames()))
        for s in samples:
            fe = pd.read_csv(t.extractfile(s + "_features.tsv.gz"), sep="\t", header=None, compression="gzip")
            ba = pd.read_csv(t.extractfile(s + "_barcodes.tsv.gz"), sep="\t", header=None, compression="gzip")[0]
            m = scipy.io.mmread(io.BytesIO(gzip.decompress(t.extractfile(s + "_matrix.mtx.gz").read()))).tocsc()
            sym = fe[1].to_numpy()
            tot = np.asarray(m.sum(axis=0)).ravel()
            mt = np.array([x.startswith("MT-") for x in sym])
            df = pd.DataFrame({"sample": s, "barcode": ba.to_numpy(), "ngenes": np.asarray((m > 0).sum(axis=0)).ravel(),
                               "total": tot, "mito": np.asarray(m[mt].sum(axis=0)).ravel() / np.maximum(tot, 1)})
            for g in XU_GENES:
                h = np.where(sym == g)[0]
                if len(h) != 1:
                    print("WARNING:", s, g, "matches", h, flush=True)
                df[g] = np.asarray(m[h].sum(axis=0)).ravel() if len(h) else 0
            rows.append(df)
            print(s, m.shape, flush=True)
    pd.concat(rows).to_csv(OUT / "cells_GSE161045.tsv.gz", sep="\t", index=False)


if __name__ == "__main__":
    for w in sys.argv[1:] or ["GSE225158", "GSE293075", "GSE161045"]:
        {"GSE225158": gse225158, "GSE293075": gse293075, "GSE161045": gse161045}[w]()
