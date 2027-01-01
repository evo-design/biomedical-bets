"""Lung endothelial classes in adult mouse, rat, pig, and human lungs from one laboratory (Raredon et al. 2019, GSE133747).

Endothelial cells are called by a pan-endothelial marker score (no PTPRC count, low epithelial score), clustered
(Leiden, resolution 1.0, fixed seeds), and each cluster is assigned to the class whose marker score (z-scored across
endothelial cells) is highest. The class marker sets never include SLC6A2; the vein set is the conserved
pulmonary-venous marker set of Schupp et al. 2021. Writes results/raredon_classes.tsv (cells with at least one count
of each gene, per species and class) and results/raredon_clusters.tsv.

    python3 analysis/rodent-lung-net/02_raredon.py
"""
import gzip
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import scipy.io  # noqa: E402

from common import IN, RES, log  # noqa: E402

sc.settings.verbosity = 0
G = IN / "raredon"
SAMPLES = {"mouse": ["GSM3926539_mMouse", "GSM3926540_fMouse"], "rat": ["GSM3926541_mRat", "GSM3926542_fRat"],
           "pig": ["GSM3926543_Pig1", "GSM3926544_Pig2"], "human": ["GSM3926545_Hum1", "GSM3926546_Hum2"]}
SETS = {
    "pan_EC": ["CLDN5", "PECAM1", "CDH5", "ERG", "TIE1", "RAMP2", "CALCRL"],
    "epi": ["EPCAM", "SFTPC", "AGER", "NKX2-1"],
    "artery": ["GJA5", "BMX", "DKK2", "HEY1", "EFNB2", "SEMA3G", "GJA4", "CXCL12", "FBLN5"],
    "vein": ["NR2F2", "IL1R1", "ACKR3", "CPE", "PRCP", "HDAC9", "PTGS1", "SELP", "VWF"],
    "capillary": ["GPIHBP1", "KIT", "APLNR", "IL7R", "FCN3", "SEMA3C", "PLVAP"],
    "aerocyte": ["CAR4", "CA4", "EDNRB", "APLN", "TBX2", "SOSTDC1", "HPGD", "FIBIN", "PRX"],
    "lymphatic": ["PROX1", "MMRN1", "CCL21", "CCL21A", "PDPN", "RELN", "TFF3", "LYVE1", "FLT4"],
    "sysvein": ["COL15A1", "VWA1", "SPRY1"],
}
SUBS = ["artery", "vein", "capillary", "aerocyte", "lymphatic", "sysvein"]
REPORT = ["SLC6A2", "SLC6A4", "VWF", "NR2F2", "CPE", "ACKR1", "CAR4", "CA4", "GPIHBP1", "GJA5", "PROX1", "CLDN5",
          "PTPRC"]


def load(s):
    m = scipy.io.mmread(gzip.open(G / f"{s}.raw.data.mtx.gz")).tocsr().T.tocsr()  # cells x genes
    genes = pd.read_csv(G / f"{s}.genes.tsv.gz", sep="\t", index_col=0).iloc[:, 0].astype(str).values
    bcs = pd.read_csv(G / f"{s}.barcodes.tsv.gz", sep="\t", index_col=0).iloc[:, 0].astype(str).values
    a = ad.AnnData(X=m.astype(np.float32), obs=pd.DataFrame(index=bcs), var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    a.obs["sample"] = s
    return a


rows, cl_rows = [], []
for spc, ss in SAMPLES.items():
    a = ad.concat([load(s) for s in ss], join="inner", merge="same")
    up = {g.upper(): g for g in a.var_names}
    a.layers["counts"] = a.X.copy()
    sc.pp.filter_cells(a, min_genes=200)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    for k, lst in SETS.items():
        gl = [up[g] for g in lst if g in up]
        if not gl:
            raise SystemExit(f"{spc}: no genes of set {k}")
        a.obs[k] = sc.tl.score_genes(a, gl, copy=True, use_raw=False, random_state=0).obs["score"]
        log(spc, k, "genes used:", gl)
    cnt = a.layers["counts"]

    def det(g, m=cnt, names=a.var_names):
        return np.asarray(m[:, names.get_loc(up[g])].todense()).ravel() > 0

    a.obs["is_EC"] = (a.obs["pan_EC"] > 0.5) & (~det("PTPRC")) & (a.obs["epi"] < 0.5)
    e = a[a.obs["is_EC"]].copy()
    log(spc, "cells", a.n_obs, "endothelial", e.n_obs)
    sc.pp.highly_variable_genes(e, n_top_genes=2000)
    sc.pp.pca(e, n_comps=30, random_state=0)
    sc.pp.neighbors(e, n_neighbors=15, random_state=0)
    sc.tl.leiden(e, resolution=1.0, key_added="cl", flavor="igraph", n_iterations=2, directed=False, random_state=0)
    z = e.obs[SUBS].apply(lambda c: (c - c.mean()) / (c.std() + 1e-9))
    cm = z.groupby(e.obs["cl"], observed=True).mean()
    lab = cm.idxmax(axis=1)
    for c in cm.index:  # a systemic-venous cluster must also look venous; otherwise take the next best class
        if lab[c] == "sysvein" and cm.loc[c, "vein"] < 0:
            lab[c] = cm.loc[c].drop("sysvein").idxmax()
    e.obs["ec_class"] = e.obs["cl"].map(lab).astype(str)
    ec = e.layers["counts"]

    def frac_cols(idx):
        r = {}
        for g in REPORT:
            if g in up:
                x = np.asarray(ec[idx][:, e.var_names.get_loc(up[g])].todense()).ravel() > 0
                r[f"pos_{g}"] = int(x.sum())
        return r

    for c in cm.index:
        idx = np.nonzero((e.obs["cl"] == c).values)[0]
        r = {"species": spc, "cluster": str(c), "class": lab[c], "n": len(idx)}
        r.update({f"z_{k}": round(float(cm.loc[c, k]), 4) for k in SUBS})
        r.update(frac_cols(idx))
        cl_rows.append(r)
    for cls in sorted(e.obs["ec_class"].unique()):
        idx = np.nonzero((e.obs["ec_class"] == cls).values)[0]
        r = {"species": spc, "class": cls, "n": len(idx)}
        r.update({f"n_{s.split('_')[1]}": int((e.obs["sample"].iloc[idx] == s).sum()) for s in ss})
        r.update(frac_cols(idx))
        rows.append(r)
    d = det("SLC6A2")
    noec = ~a.obs["is_EC"].values
    rows.append({"species": spc, "class": "all cells", "n": a.n_obs, "pos_SLC6A2": int(d.sum())})
    rows.append({"species": spc, "class": "non-endothelial cells", "n": int(noec.sum()), "pos_SLC6A2": int(d[noec].sum())})
    log(pd.DataFrame([r for r in rows if r["species"] == spc]).to_string())

pd.DataFrame(rows).to_csv(RES / "raredon_classes.tsv", sep="\t", index=False)
pd.DataFrame(cl_rows).to_csv(RES / "raredon_clusters.tsv", sep="\t", index=False)
log("done")
