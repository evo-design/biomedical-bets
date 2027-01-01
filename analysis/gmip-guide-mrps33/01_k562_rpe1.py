"""K562 genome-wide and RPE1 Perturb-seq (Replogle et al. 2022, z-normalized pseudobulk): the GMIP profile, MRPS33
mRNA under every perturbation, and the same-site PDLIM2 guide pairs.

Values are z-scores of each gene's mean expression in the perturbed cells relative to non-targeting cells, as
released. Unless stated, one row per target gene is kept (the guide pair with the most cells). The small-subunit
set is every MRPS* gene plus DAP3, PTCD3, AURKAIP1 and CHCHD1 (the 28S proteins without an MRPS name).

Outputs: results/k562_summary.json, results/k562_mrps33_by_perturbation.tsv, results/k562_mean_r_to_mrps.tsv,
results/rpe1_summary.json, results/rpe1_mrps33_by_perturbation.tsv
"""
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "gmip-guide-mrps33" / "dl" / "gwps"
R = A / "results"
R.mkdir(exist_ok=True)
SSU_EXTRA = {"DAP3", "PTCD3", "AURKAIP1", "CHCHD1"}


def is_ssu(g):
    return g.startswith("MRPS") or g in SSU_EXTRA


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    o = np.argsort(p, kind="stable")
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


def load(name):
    a = ad.read_h5ad(DL / name)
    obs = a.obs.copy()
    obs["row"] = np.arange(a.n_obs)
    obs["gene"] = obs.index.to_series().str.split("_").str[1].values
    obs["label"] = obs.index.astype(str)
    obs = obs[~obs.gene.str.contains("non-targeting")].copy()
    feat = a.var.gene_name.astype(str).values
    return obs, np.asarray(a.X, dtype=np.float64), feat


# ================================================================ K562 genome-wide
obs, X, feat = load("K562_gwps_normalized_bulk_01.h5ad")
fidx = {f: i for i, f in enumerate(feat)}
dedup = obs.sort_values(["num_cells_filtered", "row"], ascending=[False, True]).drop_duplicates("gene").copy()
dedup["q"] = bh(dedup.energy_test_p_value.values)
genes = dedup.gene.values
row_of = dict(zip(dedup.gene, dedup.row))
Xd = X[dedup.row.values]
top = np.argsort(-Xd.var(0), kind="stable")[:2000]
c33 = fidx["MRPS33"]
S = {"n_rows_targeting": int(len(obs)), "n_targets": int(len(dedup)), "n_features": int(len(feat))}

g = X[row_of["GMIP"]]
gm = dedup.set_index("gene").loc["GMIP"]
S["GMIP_label"] = str(gm.label)
S["GMIP_ncells"] = int(gm.num_cells_filtered)
S["GMIP_control_expr"] = float(gm.control_expr)
S["GMIP_measured_as_feature"] = bool("GMIP" in fidx)
S["GMIP_q"] = float(gm.q)


def r(x, y, idx):
    return float(np.corrcoef(x[idx], y[idx])[0, 1])


for t in ["MRPS35", "MRPS21", "MRPS28", "MRPS33"]:
    S[f"r_GMIP_{t}_top2000"] = r(g, X[row_of[t]], top)
for f in ["MT-CO3", "MT-CO1", "MT-ND3", "MRPS33"]:
    S[f"z_GMIP_{f}"] = float(g[fidx[f]])

# MRPS33 mRNA under every target (one row per target)
z33 = pd.DataFrame({"gene": genes, "label": dedup.label.values, "n_cells": dedup.num_cells_filtered.values.astype(int),
                    "mrps33_z": Xd[:, c33], "ssu": [is_ssu(x) for x in genes]})
z33["rank_low"] = z33.mrps33_z.rank(method="min").astype(int)
S["MRPS33_rank_GMIP"] = int(z33.set_index("gene").loc["GMIP", "rank_low"])
S["MRPS33_rank_of_n"] = int(len(z33))
S["MRPS33_lowest3"] = z33.sort_values("mrps33_z").head(3)[["gene", "mrps33_z"]].values.tolist()
S["MRPS33_z_self"] = float(z33.set_index("gene").loc["MRPS33", "mrps33_z"])
S["MRPS33_self_ncells"] = int(z33.set_index("gene").loc["MRPS33", "n_cells"])
oth = z33[z33.ssu & (z33.gene != "MRPS33")]
S["MRPS33_other_ssu_n"] = int(len(oth))
S["MRPS33_other_ssu_median"] = float(oth.mrps33_z.median())
S["MRPS33_other_ssu_min"] = float(oth.mrps33_z.min())
S["MRPS33_other_ssu_max"] = float(oth.mrps33_z.max())
S["MRPS33_pct_GMIP"] = float((z33.mrps33_z <= z33.set_index("gene").loc["GMIP", "mrps33_z"]).mean())
z33.sort_values(["mrps33_z", "gene"]).to_csv(R / "k562_mrps33_by_perturbation.tsv", sep="\t", index=False,
                                             float_format="%.6g")

# every guide pair of PDLIM2, GMIP and MRPS33 (all rows), ranked among all targeting rows
allz = X[obs.row.values, c33]
alln = obs.num_cells_filtered.values
ref35, ref33 = X[row_of["MRPS35"]], X[row_of["MRPS33"]]
pairs = {}
for lab in sorted(obs.label[obs.gene.isin(["PDLIM2", "GMIP", "MRPS33"])]):
    i = int(obs.set_index("label").loc[lab, "row"])
    pairs[lab] = dict(n_cells=int(obs.set_index("label").loc[lab, "num_cells_filtered"]), mrps33_z=float(X[i, c33]),
                      rank_low_all_rows=int((allz < X[i, c33]).sum()) + 1, n_rows=int(len(allz)),
                      max_cells_rows_below=int(alln[allz < X[i, c33]].max()) if (allz < X[i, c33]).any() else 0,
                      r_MRPS35_top2000=r(X[i], ref35, top), r_MRPS33_top2000=r(X[i], ref33, top),
                      mt_co3_z=float(X[i, fidx["MT-CO3"]]), pdlim2_z=float(X[i, fidx["PDLIM2"]]) if "PDLIM2" in fidx else None)
S["pairs"] = pairs

# how mitoribosome-like is GMIP compared with all other phenotypic perturbations?
ph = dedup[dedup.q < 0.05].copy()
Xph = np.clip(X[ph.row.values], -10, 10)
topph = np.argsort(-Xph.var(0), kind="stable")[:2000]
Mc = Xph[:, topph] - Xph[:, topph].mean(1, keepdims=True)
Mn = Mc / np.linalg.norm(Mc, axis=1, keepdims=True)
phg = list(ph.gene)
mrps_ph = [x for x in phg if x.startswith("MRPS")]
mrps_idx = [phg.index(x) for x in mrps_ph]
Rm = Mn @ Mn[mrps_idx].T
# mean over the MRPS knockdowns; an MRPS knockdown's own row leaves out its correlation with itself (r = 1)
r_sum = Rm.sum(1)
r_n = np.full(len(phg), float(len(mrps_idx)))
for j, i in enumerate(mrps_idx):
    r_sum[i] -= Rm[i, j]
    r_n[i] -= 1
meanr = pd.DataFrame({"gene": phg, "mean_r_mrps": r_sum / r_n, "is_mrps": [x in mrps_ph for x in phg]})
non = meanr[~meanr.is_mrps]
S["n_phenotypic"] = int(len(ph))
S["n_mrps_phenotypic"] = int(len(mrps_ph))
S["meanr_GMIP"] = float(meanr.set_index("gene").loc["GMIP", "mean_r_mrps"])
S["meanr_rank_GMIP_non_mrps"] = int((non.mean_r_mrps > S["meanr_GMIP"]).sum()) + 1
S["meanr_n_non_mrps"] = int(len(non))
S["meanr_next3"] = non.sort_values("mean_r_mrps", ascending=False).iloc[1:4][["gene", "mean_r_mrps"]].values.tolist()
S["meanr_median_non_mrps"] = float(non.mean_r_mrps.median())
S["meanr_median_mrps"] = float(meanr[meanr.is_mrps].mean_r_mrps.median())
g_ph = Mn[phg.index("GMIP")]
rr = pd.Series(Mn @ g_ph, index=phg).drop("GMIP").sort_values(ascending=False)
S["top20_neighbours"] = [[k, float(v)] for k, v in rr.head(20).items()]
S["top20_n_mrps"] = int(sum(k.startswith("MRPS") for k in rr.head(20).index))
S["top20_n_mitoribosome"] = int(sum(k.startswith("MRPS") or k.startswith("MRPL") for k in rr.head(20).index))
meanr.sort_values(["mean_r_mrps", "gene"], ascending=[False, True]).to_csv(R / "k562_mean_r_to_mrps.tsv", sep="\t",
                                                                           index=False, float_format="%.6g")
# control expression of all targets (for the "barely expressed" comparison)
S["control_expr_frac_targets_below_GMIP"] = float((dedup.control_expr < S["GMIP_control_expr"]).mean())
(R / "k562_summary.json").write_text(json.dumps(S, indent=1) + "\n")
print(json.dumps({k: v for k, v in S.items() if k not in ("pairs",)}, indent=1)[:3000])
print(json.dumps(pairs, indent=1))

# ================================================================ RPE1 essential-scale
obs, X, feat = load("rpe1_normalized_bulk_01.h5ad")
fidx = {f: i for i, f in enumerate(feat)}
dedup = obs.sort_values(["num_cells_filtered", "row"], ascending=[False, True]).drop_duplicates("gene").copy()
c33 = fidx["MRPS33"]
z = pd.DataFrame({"gene": dedup.gene.values, "n_cells": dedup.num_cells_filtered.values.astype(int),
                  "mrps33_z": X[dedup.row.values, c33], "ssu": [is_ssu(x) for x in dedup.gene.values]})
z["rank_low"] = z.mrps33_z.rank(method="min").astype(int)
zi = z.set_index("gene")
oth = z[z.ssu & (z.gene != "MRPS33")]
S2 = {"n_targets": int(len(z)), "GMIP_ncells": int(zi.loc["GMIP", "n_cells"]), "MRPS33_z_GMIP": float(zi.loc["GMIP", "mrps33_z"]),
      "MRPS33_rank_GMIP": int(zi.loc["GMIP", "rank_low"]), "MRPS33_pct_GMIP": float((z.mrps33_z <= zi.loc["GMIP", "mrps33_z"]).mean()),
      "MRPS33_z_self": float(zi.loc["MRPS33", "mrps33_z"]), "MRPS33_other_ssu_n": int(len(oth)),
      "MRPS33_other_ssu_median": float(oth.mrps33_z.median()), "MT-CO3_z_GMIP": float(X[int(dedup.set_index("gene").loc["GMIP", "row"]), fidx["MT-CO3"]])}
z.sort_values(["mrps33_z", "gene"]).to_csv(R / "rpe1_mrps33_by_perturbation.tsv", sep="\t", index=False, float_format="%.6g")
(R / "rpe1_summary.json").write_text(json.dumps(S2, indent=1) + "\n")
print(json.dumps(S2, indent=1))
