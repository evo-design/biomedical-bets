"""Step 4. Do splenic endothelial cells of the cynomolgus macaque and the mouse express CD8A?

Cynomolgus macaque: one spleen, 10x 3' (Qu et al. 2022, GSM5901088), clustered here (fixed seeds) and annotated by
markers; T cells of the same sample (clusters with CD3D or CD3E in at least half of their cells; CD3E is detected in
only about a quarter of the T cells of this sample) are the positive control for CD8A detection. Fractions over empty
groups are written as null. Mouse: CD45- CD31+ sorted endothelial
cells of 11 organs (Kalucka et al. 2020, E-MTAB-8077).

Outputs (results/): cyno_clusters.tsv, cyno_groups.tsv, mouse_ec_organs.tsv, nhp_mouse_numbers.json
"""
import gzip

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

from common import DL, RES, write_json, write_tsv

SEED = 0
CYNO_CD8B = "ENSMFAG00000000257"   # Ensembl one-to-many orthologue of human CD8B (symbol missing in the feature table)
MARKERS = ["CD8A", "CD8B", "CD3E", "CD3D", "TRAC", "KLRF1", "NKG7", "PTPRC", "PECAM1", "CDH5", "VWF", "STAB2",
           "FHOD1", "SIRPA", "LYVE1", "ACKR1", "MS4A1", "CD68", "HBB"]


def load_cyno():
    d = DL / "cyno_spleen"
    feats = pd.read_csv(d / "GSM5901088_Spleen_features.tsv.gz", sep="\t", header=None, names=["id", "name", "type"])
    bcs = pd.read_csv(d / "GSM5901088_Spleen_barcodes.tsv.gz", sep="\t", header=None)[0]
    with gzip.open(d / "GSM5901088_Spleen_matrix.mtx.gz", "rb") as fh:
        m = scipy.io.mmread(fh).tocsr().T.tocsr()          # cells x genes
    names = feats["name"].where(feats["id"] != CYNO_CD8B, "CD8B").to_numpy()
    ad = sc.AnnData(X=m.astype(np.float32), obs=pd.DataFrame(index=bcs.to_numpy()),
                    var=pd.DataFrame(index=pd.Index(names, dtype=object)))
    ad.var_names_make_unique()
    return ad


def frac(x, k=1):
    """Fraction of values >= k, or None (null in JSON) for an empty group."""
    return float((np.asarray(x) >= k).mean()) if len(x) else None


def cyno():
    ad = load_cyno()
    missing = [g for g in MARKERS if g not in ad.var_names]
    if missing:
        print("WARNING: cyno markers missing:", missing)
    sc.pp.filter_cells(ad, min_genes=300)
    raw = ad.X.copy()
    tot = np.asarray(raw.sum(axis=1)).ravel()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, flavor="seurat")
    sc.pp.pca(ad, n_comps=30, mask_var="highly_variable", svd_solver="arpack", random_state=SEED)
    sc.pp.neighbors(ad, n_neighbors=15, random_state=SEED)
    sc.tl.leiden(ad, resolution=1.0, random_state=SEED, flavor="igraph", n_iterations=2, directed=False)
    genes = [g for g in MARKERS if g in ad.var_names]
    cols = [ad.var_names.get_loc(g) for g in genes]
    counts = pd.DataFrame(raw[:, cols].toarray(), columns=genes, index=ad.obs_names)
    counts["cluster"] = ad.obs["leiden"].astype(int).to_numpy()
    counts["total_umi"] = tot
    cl = counts.groupby("cluster", sort=True).agg(
        n_cells=("CD8A", "size"),
        **{f"frac_{g}": (g, lambda x: float((x >= 1).mean())) for g in genes}).reset_index()
    # Annotation by markers: endothelial clusters have PECAM1 and CDH5 or VWF in most cells and little PTPRC.
    cl["is_endothelial"] = (cl["frac_PECAM1"] >= 0.5) & ((cl["frac_CDH5"] >= 0.3) | (cl["frac_VWF"] >= 0.3)) & \
        (cl["frac_PTPRC"] < 0.3)
    cl["is_T"] = ((cl["frac_CD3D"] >= 0.5) | (cl["frac_CD3E"] >= 0.5)) & (cl["frac_PECAM1"] < 0.5)
    write_tsv(cl, RES / "cyno_clusters.tsv")
    ec_ids = cl.loc[cl["is_endothelial"], "cluster"].tolist()
    t_ids = cl.loc[cl["is_T"], "cluster"].tolist()
    ec = counts[counts["cluster"].isin(ec_ids)]
    t = counts[counts["cluster"].isin(t_ids)]
    cd8t = t[(t["CD8B"] >= 1)]
    ec_stab2 = ec[ec["STAB2"] >= 1]
    if len(t) == 0 or len(cd8t) == 0:
        raise SystemExit("cynomolgus spleen: the T-cell positive control is empty; check the T-cell rule")
    if len(ec) == 0:
        print("WARNING: no endothelial cluster in the cynomolgus spleen sample; endothelial fractions are null")
    others = counts[~counts["cluster"].isin(ec_ids + t_ids)]
    rows = []
    for name, d in (("endothelial", ec), ("endothelial STAB2+", ec_stab2), ("T", t), ("T CD8B+", cd8t),
                    ("other", others)):
        rows.append({"group": name, "n_cells": len(d), **{f"frac_{g}": frac(d[g]) for g in genes},
                     "median_total_umi": float(d["total_umi"].median()) if len(d) else None})
    groups = pd.DataFrame(rows)
    write_tsv(groups, RES / "cyno_groups.tsv")
    return {
        "cyno_n_cells": int(ad.n_obs), "cyno_n_clusters": int(len(cl)), "cyno_endo_clusters": ec_ids,
        "cyno_n_endo": int(len(ec)), "cyno_n_endo_STAB2pos": int(len(ec_stab2)),
        "cyno_endo_frac_STAB2": frac(ec["STAB2"]), "cyno_endo_frac_FHOD1": frac(ec["FHOD1"]),
        "cyno_endo_frac_CD8A": frac(ec["CD8A"]), "cyno_endo_STAB2pos_frac_CD8A": frac(ec_stab2["CD8A"]),
        "cyno_endo_n_CD8Apos": int((ec["CD8A"] >= 1).sum()),
        "cyno_endo_frac_CD3E": frac(ec["CD3E"]), "cyno_endo_frac_PTPRC": frac(ec["PTPRC"]),
        "cyno_T_clusters": t_ids, "cyno_n_T": int(len(t)), "cyno_T_frac_CD8A": frac(t["CD8A"]),
        "cyno_cd8bT_n": int(len(cd8t)), "cyno_cd8bT_frac_CD8A": frac(cd8t["CD8A"]),
        "cyno_other_frac_CD8A": frac(others["CD8A"]),
    }


def mouse():
    d = DL / "mouse_ec"
    rows = pd.read_csv(d / "E-MTAB-8077.aggregated_counts.mtx_rows", sep="\t", header=None)[0].to_numpy()
    cols = pd.read_csv(d / "E-MTAB-8077.aggregated_counts.mtx_cols", sep="\t", header=None)[0].to_numpy()
    meta = pd.read_csv(d / "E-MTAB-8077.cell_metadata.tsv", sep="\t", usecols=["id", "organism_part"])
    meta = meta.loc[:, ~meta.columns.duplicated()]
    genes = {"Cd8a": "ENSMUSG00000053977", "Cd8b1": "ENSMUSG00000053044", "Stab2": "ENSMUSG00000035459",
             "Pecam1": "ENSMUSG00000020717", "Ptprc": "ENSMUSG00000026395", "Cd3e": "ENSMUSG00000032093"}
    with gzip.open(d / "E-MTAB-8077.aggregated_counts.mtx.gz", "rb") as fh:
        m = scipy.io.mmread(fh).tocsr()                     # genes x cells
    idx = {g: int(np.where(rows == e)[0][0]) for g, e in genes.items()}
    sub = pd.DataFrame(m[list(idx.values()), :].T.toarray(), columns=list(idx), index=cols)
    sub["total_umi"] = np.asarray(m.sum(axis=0)).ravel()
    sub = sub[sub["total_umi"] >= 500]
    sub = sub.join(meta.set_index("id"), how="inner")
    out = []
    for organ, dd in sub.groupby("organism_part", sort=True):
        out.append({"organ": organ, "n_cells": len(dd), **{f"frac_{g}": frac(dd[g]) for g in genes},
                    "umi_Cd8a": float(dd["Cd8a"].sum())})
    out = pd.DataFrame(out)
    write_tsv(out, RES / "mouse_ec_organs.tsv")
    spl = out[out["organ"] == "spleen"].iloc[0]
    n_cd8a = int((sub.loc[sub["organism_part"] == "spleen", "Cd8a"] >= 1).sum())
    return {"mouse_n_ec": int(len(sub)), "mouse_spleen_ec_n_Cd8a_pos": n_cd8a, "mouse_n_organs": int(len(out)), "mouse_spleen_n_ec": int(spl["n_cells"]),
            "mouse_spleen_ec_frac_Cd8a": float(spl["frac_Cd8a"]), "mouse_spleen_ec_umi_Cd8a": float(spl["umi_Cd8a"]),
            "mouse_spleen_ec_frac_Stab2": float(spl["frac_Stab2"]),
            "mouse_spleen_ec_frac_Cd8b1": float(spl["frac_Cd8b1"]),
            "mouse_spleen_ec_frac_Ptprc": float(spl["frac_Ptprc"]),
            "mouse_max_organ_frac_Cd8a": float(out["frac_Cd8a"].max())}


def main():
    out = {**cyno(), **mouse()}
    write_json(RES / "nhp_mouse_numbers.json", out)
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
