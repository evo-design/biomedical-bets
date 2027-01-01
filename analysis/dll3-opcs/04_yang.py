#!/usr/bin/env python3
"""Yang et al. 2022 control samples (GEO GSE163577): DLL3 detection in OPCs and in other parenchymal nuclei.

Reads the 10x filtered matrices of the 12 control samples (file names with "_C_" or "C_Ctx"), keeps nuclei with at
least 300 counts and 200 detected genes, and types them in two ways, neither of which uses DLL3:
  marker typing   for each of nine marker sets, the fraction of its genes detected; the nucleus takes the top set if
                  that fraction is at least 0.4 and leads the runner-up by at least 0.15, otherwise unassigned;
  cluster typing  library-size normalisation (1e4), log1p, 3,000 highly variable genes by sample (DLL3 excluded),
                  40 principal components, k-means with 40 clusters on the first 30 (random_state 0); each cluster
                  takes the marker set with the highest z-scored mean log1p(CP10K) across clusters.
Statistics: DLL3-positive (>= 1 count) fraction in OPCs and in other parenchyma (astrocytes, oligodendrocytes,
neurons, microglia); Fisher OR; Mantel-Haenszel OR stratified by total-count decile with its test of OR = 1.

Inputs: DATA/dll3-opcs/yang/*_filtered_feature_bc_matrix.tar.gz
Outputs: results/yang_summary.tsv, results/yang_samples.tsv, results/yang_clusters.tsv, results/yang_celltypes.tsv,
         results/yang_deciles.tsv
"""
import gzip
import io
import os
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy.stats import fisher_exact
from statsmodels.stats.contingency_tables import StratifiedTable

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
RAW = DATA / "dll3-opcs" / "yang"
MARK = {
    "OPC": ["PDGFRA", "PCDH15", "LHFPL3", "MEGF11", "VCAN", "CSPG4", "TNR", "SMOC1", "COL9A1"],
    "oligo": ["MOBP", "MOG", "ST18", "PLP1", "MBP", "TF", "CLDN11", "OPALIN"],
    "astro": ["AQP4", "GFAP", "SLC1A2", "GJA1", "ALDH1L1", "GPC5", "ADGRV1"],
    "neuron": ["SNAP25", "SYT1", "RBFOX3", "GAD1", "GAD2", "SLC17A7", "NRGN", "STMN2"],
    "microglia": ["P2RY12", "CX3CR1", "CSF1R", "C3", "DOCK8", "APBB1IP"],
    "endo": ["CLDN5", "FLT1", "VWF", "PECAM1", "ABCB1", "ATP10A"],
    "mural": ["PDGFRB", "RGS5", "ACTA2", "MYH11", "NOTCH3", "KCNJ8"],
    "fibro": ["DCN", "COL1A2", "CEMIP", "FBLN1", "COL6A3"],
    "immune": ["PTPRC", "CD3E", "CD247", "SKAP1"],
}
PAREN = ["astro", "oligo", "neuron", "microglia"]


def read_tar(path):
    with tarfile.open(path, "r:gz") as tf:
        mem = {os.path.basename(m.name): m for m in tf.getmembers() if m.isfile()}

        def rd(name):
            f = tf.extractfile(mem[name]).read()
            return gzip.decompress(f) if name.endswith(".gz") else f
        mtx = [k for k in mem if k.startswith("matrix.mtx")][0]
        feat = [k for k in mem if k.startswith("features") or k.startswith("genes")][0]
        bc = [k for k in mem if k.startswith("barcodes")][0]
        X = scipy.io.mmread(io.BytesIO(rd(mtx))).tocsr().T.tocsr()
        feats = pd.read_csv(io.BytesIO(rd(feat)), sep="\t", header=None)
        bcs = pd.read_csv(io.BytesIO(rd(bc)), sep="\t", header=None)[0].values
    return X, feats, bcs


files = sorted(f for f in os.listdir(RAW) if f.endswith("_filtered_feature_bc_matrix.tar.gz"))
ctrl = [f for f in files if re.search(r"(_C_|C_Ctx)", f)]
print("control samples", len(ctrl), ctrl, flush=True)
if len(ctrl) != 12:
    raise SystemExit(f"expected 12 control samples, found {len(ctrl)}")
mats, cellmeta, genes_ref = [], [], None
for f in ctrl:
    X, feats, bcs = read_tar(RAW / f)
    sym = feats[1].astype(str).values
    if genes_ref is None:
        genes_ref = sym
    if not (sym == genes_ref).all():
        raise SystemExit(f"{f}: feature list differs")
    tot = np.asarray(X.sum(1)).ravel()
    ng = np.asarray((X > 0).sum(1)).ravel()
    keep = (tot >= 300) & (ng >= 200)
    mats.append(X[keep])
    cellmeta.append(pd.DataFrame({"sample": f.split("_filtered")[0], "barcode": bcs[keep], "total": tot[keep]}))
    print(f, X.shape, "kept", int(keep.sum()), flush=True)
X = sp.vstack(mats).tocsr()
meta = pd.concat(cellmeta, ignore_index=True)
gene_ix = {}
for i, g in enumerate(genes_ref):
    gene_ix.setdefault(g, i)
meta["dll3"] = np.asarray(X[:, gene_ix["DLL3"]].todense()).ravel()
print("nuclei", X.shape, "DLL3 counts", int(meta.dll3.sum()), flush=True)

# marker typing
det = {}
for t, gl in MARK.items():
    ix = [gene_ix[g] for g in gl if g in gene_ix]
    det[t] = np.asarray((X[:, ix] > 0).sum(1)).ravel() / len(ix)
D = pd.DataFrame(det)
srt = np.sort(D.values, 1)
meta["T_marker"] = np.where((srt[:, -1] >= 0.4) & (srt[:, -1] - srt[:, -2] >= 0.15),
                            np.array(D.columns)[D.values.argmax(1)], "unassigned")

# cluster typing
import scanpy as sc  # noqa: E402
from sklearn.cluster import MiniBatchKMeans  # noqa: E402

ad = sc.AnnData(X.astype(np.float32))
ad.var_names = pd.Index(genes_ref).astype(str)
ad.var_names_make_unique()
ad.obs = meta.set_index(meta["sample"] + ":" + meta["barcode"].astype(str))[["sample", "total"]]
sc.pp.normalize_total(ad, target_sum=1e4)
sc.pp.log1p(ad)
sc.pp.highly_variable_genes(ad, n_top_genes=3000, batch_key="sample")
ad.var.loc[ad.var_names == "DLL3", "highly_variable"] = False
sc.pp.pca(ad, n_comps=40, mask_var="highly_variable", random_state=0)
km = MiniBatchKMeans(n_clusters=40, random_state=0, batch_size=4096, n_init=5).fit(ad.obsm["X_pca"][:, :30])
cl = km.labels_
scores = {}
for t, gl in MARK.items():
    gl2 = [g for g in gl if g in ad.var_names]
    scores[t] = pd.Series(np.asarray(ad[:, gl2].X.mean(1)).ravel()).groupby(cl).mean()
S = pd.DataFrame(scores)
Z = (S - S.mean()) / S.std()
ann = Z.idxmax(1)
meta["T_cluster"] = pd.Series(cl).map(ann).values
ct = S.copy()
ct["annotation"] = ann
ct["n"] = pd.Series(cl).value_counts().sort_index()
ct["dll3_frac"] = meta.groupby(cl)["dll3"].apply(lambda x: (x > 0).mean())
ct.index.name = "cluster"
ct.to_csv(RES / "yang_clusters.tsv", sep="\t", float_format="%.6g")


def stats(typ):
    m = meta[meta[typ].isin(["OPC"] + PAREN)].copy()
    m["is_opc"] = m[typ] == "OPC"
    m["pos"] = m.dll3 > 0
    m["dec"] = pd.qcut(m.total.rank(method="first"), 10, labels=False)
    a = int((m.is_opc & m.pos).sum()); b = int((m.is_opc & ~m.pos).sum())
    c = int((~m.is_opc & m.pos).sum()); e = int((~m.is_opc & ~m.pos).sum())
    f_or, f_p = fisher_exact([[a, b], [c, e]])
    tabs = [np.array([[(g.is_opc & g.pos).sum(), (g.is_opc & ~g.pos).sum()],
                      [(~g.is_opc & g.pos).sum(), (~g.is_opc & ~g.pos).sum()]], dtype=float)
            for _, g in m.groupby("dec")]
    st = StratifiedTable(tabs)
    lo, hi = st.oddsratio_pooled_confint()
    return dict(typing=typ, n_opc=a + b, opc_pos=a, opc_frac=a / (a + b), other_n=c + e, other_pos=c,
                other_frac=c / (c + e), fisher_or=f_or, fisher_p=f_p, mh_or=st.oddsratio_pooled, mh_lo=lo, mh_hi=hi,
                mh_p=st.test_null_odds(correction=True).pvalue, opc_median_total=float(m.loc[m.is_opc, "total"].median()),
                other_median_total=float(m.loc[~m.is_opc, "total"].median()))


res = pd.DataFrame([stats("T_marker"), stats("T_cluster")])
res.to_csv(RES / "yang_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(res.T.to_string(), flush=True)
ps = meta[meta.T_cluster == "OPC"].groupby("sample")["dll3"].agg(n="size", pos=lambda x: int((x > 0).sum())).reset_index()
ps["frac"] = ps.pos / ps.n
ps.to_csv(RES / "yang_samples.tsv", sep="\t", index=False, float_format="%.6g")
print(ps.to_string(), flush=True)
print(pd.crosstab(meta.T_marker, meta.T_cluster).to_string(), flush=True)
ctt = pd.concat([meta.groupby(t).dll3.agg(n="size", pos=lambda x: int((x > 0).sum())).reset_index().rename(columns={t: "ctype"})
                 .assign(typing=t) for t in ("T_marker", "T_cluster")], ignore_index=True)
ctt["frac"] = ctt.pos / ctt.n
ctt[["typing", "ctype", "n", "pos", "frac"]].sort_values(["typing", "ctype"]).to_csv(RES / "yang_celltypes.tsv", sep="\t",
                                                                                     index=False, float_format="%.6g")
m = meta[meta.T_cluster.isin(["OPC"] + PAREN)].copy()
m["decile"] = pd.qcut(m.total.rank(method="first"), 10, labels=False) + 1
m["group"] = np.where(m.T_cluster == "OPC", "OPC", "other parenchyma")
dec = m.groupby(["decile", "group"]).agg(n=("dll3", "size"), pos=("dll3", lambda x: int((x > 0).sum())),
                                          median_total=("total", "median")).reset_index()
dec["frac"] = dec.pos / dec.n
dec.to_csv(RES / "yang_deciles.tsv", sep="\t", index=False, float_format="%.6g")
print(dec.to_string(), flush=True)
