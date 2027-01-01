"""Which other public human striatal matrices show the same loss.

For each matrix: pseudobulk CPM over all nuclei against GSE225158. Both CPMs are normalized over the same genes: the
genes measurable in GSE161045, GSE293075, and GSE225158 (results/n2_universe.tsv, written by 02_classes.py) that the
matrix contains, so that the two primary matrices give exactly the ratios of 02_classes.py. A gene is low when
(CPM + 0.01) / (reference CPM + 0.01) < 0.1, counted only for genes present by name. The matrix
shows the signature when >= 50% of the same-strand nested class is low and <= 10% of the opposite-strand class.
ADORA2A in D2-only spiny nuclei: >= 300 genes, one of PPP1R1B/PDE10A/RGS9 and one of GAD1/GAD2/SLC32A1, DRD2 > 0,
DRD1 = 0. The reference each study states (or its feature list) decides whether it is expected to be affected:
readthrough genes present (10x GRCh38-1.2.0 or -3.0.0, or unfiltered GENCODE) versus absent (10x 2020-A or later).
Usage: python 03_survey.py [dataset ...]   (default: all)
Outputs: results/survey.tsv, results/survey_genes_<dataset>.tsv
"""
import json
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
W = DATA / "readthrough-undercount" / "work"
G = DATA / "readthrough-undercount" / "dl" / "geo"
CX = DATA / "readthrough-undercount" / "dl" / "cellxgene"
n2 = pd.read_csv(R / "n2_genes.tsv", sep="\t").set_index("gene")
UNI = pd.read_csv(R / "n2_universe.tsv", sep="\t").set_index("gene")["ou"]   # GSE225158 totals of the CPM universe
MK = ["ADORA2A", "PENK", "GPR6", "DRD1", "DRD2", "PPP1R1B", "PDE10A", "RGS9", "GAD1", "GAD2", "SLC32A1", "TAC1",
      "SPECC1L-ADORA2A", "MTAP", "SSTR2"]
EXPECT = {  # stated reference -> expected to carry readthrough genes
    "GSE161045": ("GENCODE v27 pre-mRNA (feature list)", True),
    "GSE293075": ("Cell Ranger mkref on GENCODE (feature list)", True),
    "GSE152058": ("10x GRCh38-3.0.0 pre-mRNA", True),
    "Tran2021_NAc": ("10x GRCh38-3.0.0 pre-mRNA, reconfigured", True),
    "GSE180928": ("10x GRCh38-1.2.0, DropEst", True),
    "GSE307587": ("10x GRCh38-2020-A", False),
    "GSE327450": ("10x GRCh38-2020-A or later", False),
    "GSE344678": ("10x GRCh38-2020-A or later", False),
}


def classify(s):
    """s: gene totals of one matrix, unique names. CPM of the matrix and of GSE225158 over the universe genes the
    matrix contains; returns the classed genes with ratio and low flag, and the number of universe genes used."""
    u = s.index[s.index.isin(UNI.index)]
    if not len(u):
        raise ValueError("no genes of the CPM universe in this matrix")
    cpm = s / s[u].sum() * 1e6
    ref = UNI[u] / UNI[u].sum() * 1e6
    d = n2[n2.cls.isin(["same", "opposite", "other"])].copy()
    d["present"] = d.index.isin(cpm.index)
    d["cpm"] = cpm.reindex(d.index)
    d["ref_cpm"] = ref.reindex(d.index)
    d["ratio"] = (d.cpm + 0.01) / (d.ref_cpm + 0.01)
    d["low"] = d.ratio < 0.1
    return d, cpm, len(u)


def summarize(name, M, genes, ngenes=None, extra=None):
    """M: csr nuclei x genes (counts); genes: names (may repeat)."""
    genes = pd.Index(pd.Series(genes).astype(str))
    tot = np.asarray(M.sum(axis=0)).ravel().astype(float)
    libsum = tot.sum()
    s = pd.Series(tot, index=genes)
    s = s[~s.index.duplicated(keep=False)]
    d, cpm, n_uni = classify(s)
    res = dict(dataset=name, stated_reference=EXPECT[name][0], expected_affected=EXPECT[name][1],
               n_nuclei=int(M.shape[0]), n_features=len(genes), total_umis=int(libsum), cpm_universe_genes=n_uni)
    for c in ["same", "opposite", "other"]:
        x = d[d.cls == c]
        p = x[x.present]
        res[f"{c}_n"] = len(x)
        res[f"{c}_present"] = len(p)
        res[f"{c}_low"] = int(p.low.sum())
        res[f"{c}_frac_low"] = round(float(p.low.mean()), 4) if len(p) else np.nan
    res["signature"] = bool(res["same_frac_low"] >= 0.5 and res["opposite_frac_low"] <= 0.1)
    res["concordant"] = res["signature"] == res["expected_affected"]
    for gname in ["ADORA2A", "MTAP", "SSTR2", "SPECC1L-ADORA2A", "GPR6", "PENK"]:
        res[f"cpm_{gname}"] = round(float(cpm.get(gname, np.nan)), 3)
    dupl = genes.duplicated(keep=False)
    gi = {gg: i for i, gg in enumerate(genes) if gg in MK and not dupl[i]}

    def col(gg):
        if gg not in gi:
            return np.zeros(M.shape[0])
        return np.asarray(M[:, gi[gg]].todense()).ravel()
    if ngenes is None:
        ngenes = np.diff(M.indptr)
    spiny = ((col("PPP1R1B") > 0) | (col("PDE10A") > 0) | (col("RGS9") > 0)) & \
            ((col("GAD1") > 0) | (col("GAD2") > 0) | (col("SLC32A1") > 0))
    d2 = (ngenes >= 300) & spiny & (col("DRD2") > 0) & (col("DRD1") == 0)
    res["d2_only_n"] = int(d2.sum())
    res["adora2a_in_matrix"] = "ADORA2A" in gi
    for gg in ["ADORA2A", "PENK", "GPR6"]:
        res[f"d2_{gg}_det"] = int((col(gg)[d2] > 0).sum()) if gg in gi else np.nan
        res[f"d2_{gg}_frac"] = round(res[f"d2_{gg}_det"] / max(res["d2_only_n"], 1), 4) if gg in gi else np.nan
    if extra:
        res.update(extra)
    d[["cls", "low_both", "present", "cpm", "ref_cpm", "ratio", "low"]].to_csv(
        R / f"survey_genes_{name}.tsv", sep="\t", float_format="%.6g")
    print(json.dumps(res, default=str), flush=True)
    return res


def load_10x_mtx(prefix):
    feats = pd.read_csv(str(prefix) + "features.tsv.gz", sep="\t", header=None)
    m = mmread(str(prefix) + "matrix.mtx.gz").tocsc()
    keep = (feats[2] == "Gene Expression").to_numpy() if feats.shape[1] > 2 else np.ones(len(feats), bool)
    return m[keep].T.tocsr(), feats[1][keep].astype(str).tolist()


def load_10x_h5(fn):
    with h5py.File(fn) as h:
        g = h["matrix"]
        m = sparse.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:]))
        nm = g["features/name"][:].astype(str)
        ft = g["features/feature_type"][:].astype(str)
    keep = ft == "Gene Expression"
    return m[keep].T.tocsr(), nm[keep].tolist()


def run(key):
    if key in ("GSE161045", "GSE293075"):
        # genome-wide part from the gene totals, D2 part from the marker panel written by 01_extract.py
        t = pd.read_csv(W / f"totals_{key}.tsv", sep="\t")
        cells = pd.read_csv(W / f"cells_{key}.tsv", sep="\t")
        P = sparse.load_npz(W / f"panel_{key}.npz").tocsr()
        pg = pd.read_csv(W / f"panel_{key}_genes.txt", header=None)[0].astype(str).tolist()
        res = summarize(key, sparse.csr_matrix(t.total.to_numpy(float)[None, :]), t.gene.astype(str).tolist(), ngenes=np.array([0]))
        ng = cells["ngenes"].to_numpy() if "ngenes" in cells else cells["ngenes_mtx"].to_numpy()
        res2 = summarize(key, P, pg, ngenes=ng)
        res.update({k: v for k, v in res2.items() if k.startswith("d2_")})
        res["n_nuclei"] = len(cells)
        res["note"] = "genome-wide from gene totals; D2 nuclei from the marker panel"
        # survey_genes_<key>.tsv must hold the genome-wide version
        summarize_genomewide_only(key, t)
        return res
    if key == "GSE152058":
        rd = pd.read_csv(G / "GSE152058_human_snRNA_processed_rowdata.tsv.gz", sep="\t")
        cd = pd.read_csv(G / "GSE152058_human_snRNA_processed_coldata.tsv.gz", sep="\t")
        m = mmread(G / "GSE152058_human_snRNA_processed_counts.mtx.gz").T.tocsr()
        assert m.shape == (len(cd), len(rd)), (m.shape, len(cd), len(rd))
        lab = cd.CellType.astype(str).to_numpy()
        ad = np.asarray(m[:, rd.Gene.astype(str).tolist().index("ADORA2A")].todense()).ravel()
        extra = {"author_D2_n": int((lab == "D2_MSN").sum()), "author_D2_ADORA2A_det": int((ad[lab == "D2_MSN"] > 0).sum())}
        return summarize(key, m, rd.Gene.astype(str).tolist(), extra=extra)
    if key == "Tran2021_NAc":
        with h5py.File(CX / "d7cff847-6403-44a6-ad8a-2f5a783639dd.h5ad") as h:
            X = h["X"]
            m = sparse.csr_matrix((X["data"][:], X["indices"][:], X["indptr"][:]), shape=tuple(X.attrs["shape"]))
            fn = h["var/feature_name"]
            names = (fn["categories"][:].astype(str)[fn["codes"][:]] if isinstance(fn, h5py.Group) else fn[:].astype(str))
            ct = h["obs/cell_type"]
            lab = ct["categories"][:].astype(str)[ct["codes"][:]]
            prim = h["obs/is_primary_data"][:]
        assert np.allclose(m.data[:1_000_000], np.round(m.data[:1_000_000])), "X is not raw counts"
        m = m[prim.astype(bool)]
        lab = lab[prim.astype(bool)]
        names = list(names)
        ad = np.asarray(m[:, names.index("ADORA2A")].todense()).ravel()
        ip = lab == "indirect pathway medium spiny neuron"
        extra = {"author_D2_n": int(ip.sum()), "author_D2_ADORA2A_det": int((ad[ip] > 0).sum())}
        return summarize(key, m, names, extra=extra)
    if key == "GSE180928":
        meta = pd.read_csv(G / "GSE180928_metadata.csv.gz", index_col=0)
        meta.index = meta.index.str.replace("-", ".")   # the count table header uses '.' where the metadata uses '-'
        keep_cells = set(meta.index[meta.Location.isin(["Caudate", "Accumbens"])])
        hdr = pd.read_csv(G / "GSE180928_filtered_cell_counts.csv.gz", nrows=0, index_col=0).columns
        idx = [0] + [i + 1 for i, c in enumerate(hdr) if c in keep_cells]
        chunks, genes = [], []
        for ch in pd.read_csv(G / "GSE180928_filtered_cell_counts.csv.gz", index_col=0, usecols=idx, chunksize=1000):
            genes += ch.index.astype(str).tolist()
            chunks.append(sparse.csr_matrix(ch.to_numpy(dtype=np.float32)))
        m = sparse.vstack(chunks).T.tocsr()
        return summarize(key, m, genes, extra={"note": "gene-filtered matrix; caudate and accumbens cells"})
    if key in ("GSE307587", "GSE327450", "GSE344678"):
        mats, genes0 = [], None
        if key == "GSE307587":
            for s in ["GSM9227466_1c_NAc-", "GSM9227467_2c_NAc-"]:
                m, g = load_10x_mtx(G / s)
                genes0 = genes0 or g
                assert g == genes0
                mats.append(m)
        else:
            pre = "GSM9657" if key == "GSE327450" else "GSM99832"
            for f in sorted(f for f in os.listdir(G) if f.endswith("_raw_feature_bc_matrix.h5") and f.startswith(pre)):
                m, g = load_10x_h5(G / f)
                genes0 = genes0 or g
                assert g == genes0
                mats.append(m)
        m = sparse.vstack(mats).tocsr()
        m = m[np.asarray(m.sum(axis=1)).ravel() >= 1000]   # nuclei = barcodes with >= 1,000 UMIs
        return summarize(key, m, genes0, extra={"note": f"{len(mats)} libraries; barcodes with >= 1,000 UMIs"})
    raise KeyError(key)


def summarize_genomewide_only(key, t):
    s = t[~t.dup].set_index("gene").total.astype(float)
    d, _, _ = classify(s)
    d[["cls", "low_both", "present", "cpm", "ref_cpm", "ratio", "low"]].to_csv(
        R / f"survey_genes_{key}.tsv", sep="\t", float_format="%.6g")


def reference_d2():
    """ADORA2A in D2-only spiny nuclei of the comparison matrix itself (same rule), from the 01_extract.py panel."""
    cells = pd.read_csv(W / "cells_GSE225158.tsv", sep="\t")
    P = sparse.load_npz(W / "panel_GSE225158.npz").tocsr()
    pg = pd.read_csv(W / "panel_GSE225158_genes.txt", header=None)[0].astype(str).tolist()
    gi = {g: i for i, g in enumerate(pg)}
    col = lambda g: np.asarray(P[:, gi[g]].todense()).ravel()  # noqa: E731
    spiny = ((col("PPP1R1B") > 0) | (col("PDE10A") > 0) | (col("RGS9") > 0)) & \
            ((col("GAD1") > 0) | (col("GAD2") > 0) | (col("SLC32A1") > 0))
    d2 = (cells.ngenes.to_numpy() >= 300) & spiny & (col("DRD2") > 0) & (col("DRD1") == 0)
    res = {"dataset": "GSE225158", "d2_only_n": int(d2.sum())}
    for g in ["ADORA2A", "PENK", "GPR6"]:
        res[f"d2_{g}_det"] = int((col(g)[d2] > 0).sum())
        res[f"d2_{g}_frac"] = round(res[f"d2_{g}_det"] / res["d2_only_n"], 4)
    print(json.dumps(res), flush=True)
    pd.DataFrame([res]).to_csv(R / "survey_reference_d2.tsv", sep="\t", index=False)


ALL = ["GSE161045", "GSE293075", "GSE152058", "Tran2021_NAc", "GSE180928", "GSE307587", "GSE327450", "GSE344678"]
if __name__ == "__main__":
    keys = sys.argv[1:] or ALL
    out = [run(k) for k in keys]
    if keys == ALL:
        pd.DataFrame(out).to_csv(R / "survey.tsv", sep="\t", index=False)
        reference_d2()
