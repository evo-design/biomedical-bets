"""Per-nucleus tables (marker genes, depth, labels) from four public human striatal datasets.

Outputs (DATA/chrm3-striosome/work):
  cells_GSE225158.tsv.gz   author compartment labels (celltype2), case, region
  cells_GSE293075.tsv.gz   author SPN singlets, sample metadata (no compartment labels)
  cells_SEAAD10X.tsv.gz    SEA-AD caudate spiny-neuron nuclei with taxonomy supertypes
  cells_xenium.tsv.gz      SEA-AD caudate Xenium cells with coordinates and mapped subclass and supertype
GSE327450 is extracted by 01b_gse327450.R.
Usage: python 01_extract.py [GSE225158 GSE293075 SEAAD10X XENIUM]
"""
import gzip
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "chrm3-striosome" / "dl"
OUT = DATA / "chrm3-striosome" / "work"
OUT.mkdir(parents=True, exist_ok=True)
GENES = ["CHRM3", "DRD1", "DRD2", "PENK", "TAC1", "ADORA2A", "KCNIP1", "EPHA4", "OPRM1", "CALB1", "PDYN", "PTPRQ",
         "PDE10A", "PPP1R1B", "SEMA5B", "CRYM"]


def strings(g):
    if isinstance(g, h5py.Group):
        if "values" in g:
            return np.array([x.decode() if isinstance(x, bytes) else x for x in g["values"][:]])
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]])
        return cats[g["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]])


def gse225158():
    with h5py.File(DL / "geo" / "GSE225158_BU_OUD_Striatum_refined_all_SeuratObj_N22.h5ad", "r") as w:
        obs = pd.DataFrame({k: strings(w["obs/" + k]) for k in ["Case", "ID", "Region", "Dx_OUD", "Sex", "celltype2", "celltype3"]})
        X = w["raw/X"]
        n, k = X.attrs["shape"]
        feats = strings(w["raw/var/features"])
        M = sparse.csr_matrix((X["data"][:], X["indices"][:], X["indptr"][:]), shape=(n, k))
    obs["umi"] = np.asarray(M.sum(axis=1)).ravel().round().astype(int)
    obs["ngenes"] = M.getnnz(axis=1)
    sel = [list(feats).index(g) for g in GENES if g in set(feats)]
    sub = M[:, sel].toarray().round().astype(int)
    for j, i in enumerate(sel):
        obs[feats[i]] = sub[:, j]
    obs.to_csv(OUT / "cells_GSE225158.tsv.gz", sep="\t", index=False)
    print("GSE225158", obs.shape, flush=True)


def gse293075():
    p = DL / "geo" / "GSE293075_human_caudate_putamen_"
    names = pd.read_csv(str(p) + "features.tsv.gz", sep="\t", header=None)[1].astype(str).to_numpy()
    meta = pd.read_csv(str(p) + "metadata.tsv.gz", sep="\t", index_col=0)
    bc = pd.read_csv(str(p) + "barcodes.tsv.gz", sep="\t", header=None)[0]
    assert (meta.index.to_numpy() == bc.to_numpy()).all()
    uniq = ~pd.Series(names).duplicated(keep=False).to_numpy()
    sel = np.where(np.isin(names, GENES) & uniq)[0]
    remap = -np.ones(len(names) + 1, int)
    remap[sel + 1] = np.arange(len(sel))
    cu = np.zeros(len(bc) + 1)
    trip = []
    with gzip.open(str(p) + "matrix.mtx.gz", "rt") as f:
        line = f.readline()
        while line.startswith("%"):
            line = f.readline()
        G, C, NNZ = map(int, line.split())
        assert G == len(names) and C == len(bc)
        seen = 0
        for ch in pd.read_csv(f, sep=" ", header=None, names=["g", "c", "v"], dtype=np.int64, chunksize=40_000_000):
            g, c, v = ch.g.to_numpy(), ch.c.to_numpy(), ch.v.to_numpy()
            cu += np.bincount(c, weights=v, minlength=len(cu))
            k = remap[g] >= 0
            trip.append(np.stack([remap[g[k]], c[k] - 1, v[k]], axis=1))
            seen += len(ch)
        assert seen == NNZ
    tr = np.concatenate(trip)
    P = sparse.csr_matrix((tr[:, 2], (tr[:, 1], tr[:, 0])), shape=(len(bc), len(sel))).toarray()
    out = meta[["orig.ident", "Brain_Region", "Age", "PMI", "Sex", "Race", "doublet_status", "newannot"]].copy()
    out["umi"] = cu[1:].astype(int)
    for j, i in enumerate(sel):
        out[names[i]] = P[:, j].astype(int)
    out.index.name = "barcode"
    out.reset_index().to_csv(OUT / "cells_GSE293075.tsv.gz", sep="\t", index=False)
    print("GSE293075", out.shape, flush=True)


def seaad10x():
    D = DL / "abc"
    with h5py.File(D / "SEA-AD-CaH-10X" / "CaH-10X-raw.h5ad", "r") as f:
        var = f["var"]
        sym = list(strings(var["gene_symbol"]) if "gene_symbol" in var else strings(var[var.attrs["_index"]]))
        obs = f["obs"]
        cl = strings(obs[obs.attrs["_index"]]) if obs.attrs["_index"] in obs else strings(obs["cell_label"])
        X = f["X"]
        shape = tuple(X.attrs["shape"])
        indptr = X["indptr"][:]
        colarr = np.array([sym.index(g) for g in GENES])
        lut = -np.ones(shape[1], int)
        lut[colarr] = np.arange(len(GENES))
        out = np.zeros((shape[0], len(GENES)), dtype=np.int32)
        tot = np.zeros(shape[0], dtype=np.int64)
        step = 50000
        for r0 in range(0, shape[0], step):
            r1 = min(shape[0], r0 + step)
            s, e = indptr[r0], indptr[r1]
            idx = X["indices"][s:e]
            dat = X["data"][s:e]
            rows = np.repeat(np.arange(r0, r1), np.diff(indptr[r0:r1 + 1]))
            tot[r0:r1] += np.rint(np.bincount(rows - r0, weights=dat, minlength=r1 - r0)).astype(np.int64)
            m = lut[idx] >= 0
            out[rows[m], lut[idx[m]]] = np.rint(dat[m]).astype(np.int32)
            print("SEA-AD rows", r1, "/", shape[0], flush=True)
    cells = pd.DataFrame(out, columns=GENES)
    cells.insert(0, "cell_label", cl)
    cells["tot"] = tot
    meta = pd.read_csv(D / "SEA-AD-CaH-10X" / "cell_metadata.csv",
                       usecols=["cell_label", "donor_label", "umi_count", "doublet_score", "Used in analysis", "library_label"])
    mem = pd.read_csv(D / "SEA-AD-CaH-taxonomy" / "cell_to_cluster_membership.csv", usecols=["cell_label", "cluster_alias"])
    ann = pd.read_csv(D / "SEA-AD-CaH-taxonomy" / "cluster_to_cluster_annotation_membership.csv")
    sup = ann[ann.cluster_annotation_term_set_name == "Supertype"].set_index("cluster_alias").cluster_annotation_term_name
    sub = ann[ann.cluster_annotation_term_set_name == "Subclass"].set_index("cluster_alias").cluster_annotation_term_name
    mem["Supertype"] = mem.cluster_alias.map(sup)
    mem["Subclass"] = mem.cluster_alias.map(sub)
    cells = cells.merge(meta, on="cell_label", how="left").merge(mem, on="cell_label", how="left")
    cells = cells[cells.Subclass.isin(["STR D1 MSN", "STR D2 MSN", "STR Hybrid MSN"])]
    cells.sort_values("cell_label").to_csv(OUT / "cells_SEAAD10X.tsv.gz", sep="\t", index=False)
    print("SEA-AD 10X spiny nuclei", cells.shape, flush=True)


def xenium():
    D = DL / "abc" / "SEA-AD-CaH-Xenium"
    with h5py.File(D / "CaH-Xenium-raw.h5ad", "r") as f:
        sym = list(strings(f["var/gene_symbol"]))
        cl = strings(f["obs/cell_label"])
        X = sparse.csr_matrix((f["X/data"][:], f["X/indices"][:], f["X/indptr"][:]), shape=tuple(f["X"].attrs["shape"]))
    present = [g for g in GENES if g in sym]
    df = pd.DataFrame(X[:, [sym.index(g) for g in present]].toarray().round().astype(int), columns=present)
    df.insert(0, "cell_label", cl)
    df["tot"] = np.asarray(X.sum(1)).ravel().round().astype(int)
    meta = pd.read_csv(D / "cell_metadata.csv", usecols=["cell_label", "brain_section_label", "donor_label", "x_experiment", "y_experiment"])
    mmc = pd.read_csv(D / "mmc_results.csv", usecols=["cell_label", "Subclass", "Supertype"])
    df = df.merge(meta, on="cell_label", how="inner").merge(mmc, on="cell_label", how="left")
    df.sort_values("cell_label").to_csv(OUT / "cells_xenium.tsv.gz", sep="\t", index=False)
    print("Xenium", df.shape, "genes", present, flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or ["GSE225158", "GSE293075", "SEAAD10X", "XENIUM"]
    for w in which:
        {"GSE225158": gse225158, "GSE293075": gse293075, "SEAAD10X": seaad10x, "XENIUM": xenium}[w]()
