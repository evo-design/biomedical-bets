"""Extract gene totals, per-nucleus metadata and a marker panel from the three deposited striatal matrices.

Inputs (DATA/readthrough-undercount/dl/geo): GSE161045_RAW.tar, GSE225158 h5ad, GSE293075 human matrix + metadata.
Outputs (DATA/readthrough-undercount/work):
  totals_<ds>.tsv            gene, total UMIs over all barcodes, duplicated-name flag
  cells_<ds>.tsv             per-nucleus metadata, UMIs, genes detected
  panel_<ds>.npz (+ _genes)  sparse nuclei x marker-panel counts
  dep_<sample>.tsv           deposited per-gene UMIs of the samples whose raw reads are re-aligned (by gene_id and name)
  wl_<sample>.txt            their deposited barcodes
  gse293075_sample_totals.tsv  per-sample (orig.ident) gene totals of GSE293075
"""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "readthrough-undercount" / "dl" / "geo"
OUT = DATA / "readthrough-undercount" / "work"
OUT.mkdir(parents=True, exist_ok=True)

PANEL = sorted(set(
    "SPECC1L SPECC1L-ADORA2A ADORA2A ADORA2A-AS1 DRD1 DRD2 DRD3 TAC1 PENK PDYN PPP1R1B PDE10A RGS9 GAD1 GAD2 SLC32A1 "
    "GPR6 GPR88 GPR52 OPRD1 OPRM1 OPRK1 CHRM3 CHRM4 CHRM1 CHAT PVALB SST NPY TH RXFP1 FOXP1 FOXP2 BCL11B "
    "MTAP AL359922.1 SSTR2 AC097641.1 CRHR1 LINC02210-CRHR1 BDKRB2 AL355102.2 RBFOX3 SNAP25 MBP PLP1 AQP4 "
    "GAPDH ACTB MT-CO1".split()))
RAWRUN_SAMPLES = {"GSM4888887_CTRL1": "CTRL1", "GSM4888895_PD1": "PD1"}


def save_panel(ds, mat, names):
    sparse.save_npz(OUT / f"panel_{ds}.npz", sparse.csc_matrix(mat))
    pd.Series(names).to_csv(OUT / f"panel_{ds}_genes.txt", index=False, header=False)


def gse161045():
    tot, cells, mats, pnames = None, [], [], None
    with tarfile.open(DL / "GSE161045_RAW.tar") as t:
        for n in sorted(t.getnames()):
            if not n.endswith("matrix.mtx.gz"):
                continue
            gsm, sample = n.split("_")[:2]
            feat = pd.read_csv(t.extractfile(n.replace("matrix.mtx", "features.tsv")), compression="gzip", sep="\t", header=None)
            bc = pd.read_csv(t.extractfile(n.replace("matrix.mtx", "barcodes.tsv")), compression="gzip", sep="\t", header=None)[0]
            m = mmread(io.BytesIO(gzip.decompress(t.extractfile(n).read()))).tocsr()  # genes x cells
            assert m.shape == (len(feat), len(bc)), (m.shape, len(feat), len(bc))
            names = feat[1].astype(str).to_numpy()
            g = np.asarray(m.sum(axis=1)).ravel()
            if tot is None:
                tot, tot_names = g.astype(float), names
            else:
                assert (tot_names == names).all(), "feature lists differ between samples"
                tot = tot + g
            key = f"{gsm}_{sample}"
            if key in RAWRUN_SAMPLES:
                tag = RAWRUN_SAMPLES[key]
                pd.DataFrame({"gene_id": feat[0].astype(str), "gene": names, "umis": g.astype(int)}).to_csv(
                    OUT / f"dep_{tag}.tsv", sep="\t", index=False)
                bc.str.split("-").str[0].to_csv(OUT / f"wl_{tag}.txt", index=False, header=False)
            umi = np.asarray(m.sum(axis=0)).ravel()
            ng = m.getnnz(axis=0)
            mito = np.asarray(m[np.char.startswith(names.astype(str), "MT-")].sum(axis=0)).ravel()
            uniq = ~pd.Series(names).duplicated(keep=False).to_numpy()
            sel = np.where(np.isin(names, PANEL) & uniq)[0]
            if pnames is None:
                pnames = list(names[sel])
            assert pnames == list(names[sel])
            mats.append(m[sel].T.tocsr())
            cells.append(pd.DataFrame(dict(sample=sample, gsm=gsm, barcode=bc, umi=umi, ngenes=ng, mito=mito)))
            print("GSE161045", sample, m.shape, flush=True)
    dup = pd.Series(tot_names).duplicated(keep=False).to_numpy()
    pd.DataFrame(dict(gene=tot_names, total=tot, dup=dup)).to_csv(OUT / "totals_GSE161045.tsv", sep="\t", index=False)
    pd.concat(cells, ignore_index=True).to_csv(OUT / "cells_GSE161045.tsv", sep="\t", index=False)
    save_panel("GSE161045", sparse.vstack(mats), pnames)


def gse225158():
    with h5py.File(DL / "GSE225158_BU_OUD_Striatum_refined_all_SeuratObj_N22.h5ad", "r") as w:
        def cat(k):
            d = w["obs/" + k]
            if isinstance(d, h5py.Group):
                return d["categories"][:].astype(str)[d["codes"][:]]
            return d[:].astype(str) if d.dtype.kind in "SO" else d[:]
        obs = pd.DataFrame({k: cat(k) for k in ["ID", "Region", "Dx_OUD", "celltype1", "celltype2", "celltype3"]})
        X = w["raw/X"]
        n, k = X.attrs["shape"]
        feats = w["raw/var/features"][:].astype(str)
        M = sparse.csr_matrix((X["data"][:], X["indices"][:], X["indptr"][:]), shape=(n, k))
    print("GSE225158 loaded", M.shape, M.nnz, flush=True)
    assert np.allclose(M.data[:1_000_000], np.round(M.data[:1_000_000]))
    tot = np.asarray(M.sum(axis=0)).ravel()
    dup = pd.Series(feats).duplicated(keep=False).to_numpy()
    pd.DataFrame(dict(gene=feats, total=tot, dup=dup)).to_csv(OUT / "totals_GSE225158.tsv", sep="\t", index=False)
    obs["umi"] = np.asarray(M.sum(axis=1)).ravel()
    obs["ngenes"] = M.getnnz(axis=1)
    obs.to_csv(OUT / "cells_GSE225158.tsv", sep="\t", index=False)
    sel = np.where(np.isin(feats, PANEL) & ~dup)[0]
    save_panel("GSE225158", M[:, sel], list(feats[sel]))
    print("GSE225158 done", flush=True)


def gse293075():
    p = "GSE293075_human_caudate_putamen_"
    names = pd.read_csv(DL / (p + "features.tsv.gz"), sep="\t", header=None)[1].astype(str).to_numpy()
    meta = pd.read_csv(DL / (p + "metadata.tsv.gz"), sep="\t", index_col=0)
    bc = pd.read_csv(DL / (p + "barcodes.tsv.gz"), sep="\t", header=None)[0]
    assert (meta.index.to_numpy() == bc.to_numpy()).all()
    samp = pd.Categorical(meta["orig.ident"])
    code = np.concatenate([[0], samp.codes]).astype(np.int64)   # matrix cells are 1-based
    ng = len(names)
    uniq = ~pd.Series(names).duplicated(keep=False).to_numpy()
    sel = np.where(np.isin(names, PANEL) & uniq)[0]
    selset = np.zeros(ng + 1, bool)
    selset[sel + 1] = True
    cu = np.zeros(len(bc) + 1)
    cn = np.zeros(len(bc) + 1)
    acc = np.zeros(len(samp.categories) * (ng + 1))
    trip = []
    with gzip.open(DL / (p + "matrix.mtx.gz"), "rt") as f:
        line = f.readline()
        while line.startswith("%"):
            line = f.readline()
        G, C, NNZ = map(int, line.split())
        assert G == ng and C == len(bc)
        seen = 0
        for ch in pd.read_csv(f, sep=" ", header=None, names=["g", "c", "v"], dtype=np.int64, chunksize=40_000_000):
            g, c, v = ch.g.to_numpy(), ch.c.to_numpy(), ch.v.to_numpy()
            acc += np.bincount(code[c] * (ng + 1) + g, weights=v, minlength=acc.size)
            cu += np.bincount(c, weights=v, minlength=len(cu))
            cn += np.bincount(c, minlength=len(cn))
            k = selset[g]
            trip.append(np.stack([g[k], c[k], v[k]], axis=1))
            seen += len(ch)
            print("GSE293075 entries", seen, flush=True)
        assert seen == NNZ
    S = acc.reshape(len(samp.categories), ng + 1)[:, 1:]
    st = pd.DataFrame(S.T, columns=samp.categories, index=names)
    st.index.name = "gene"
    st.to_csv(OUT / "gse293075_sample_totals.tsv", sep="\t")
    pd.DataFrame(dict(gene=names, total=S.sum(axis=0), dup=~uniq)).to_csv(OUT / "totals_GSE293075.tsv", sep="\t", index=False)
    tr = np.concatenate(trip)
    remap = -np.ones(ng + 1, int)
    remap[sel + 1] = np.arange(len(sel))
    P = sparse.csr_matrix((tr[:, 2], (tr[:, 1] - 1, remap[tr[:, 0]])), shape=(len(bc), len(sel)))
    save_panel("GSE293075", P, list(names[sel]))
    meta = meta.reset_index().rename(columns={"index": "barcode"})
    meta["umi_mtx"] = cu[1:]
    meta["ngenes_mtx"] = cn[1:]
    meta.to_csv(OUT / "cells_GSE293075.tsv", sep="\t", index=False)
    print("GSE293075 done", flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or ["GSE161045", "GSE293075", "GSE225158"]
    for w in which:
        {"GSE161045": gse161045, "GSE293075": gse293075, "GSE225158": gse225158}[w]()
