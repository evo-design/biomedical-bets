"""Collect every number shown on the page into numbers.json, from the tables written by 03_tables.py and 03b_proteome.py.
"""
import json

import numpy as np
import pandas as pd

from common import AN, RES

L = pd.read_csv(RES / "expression_long.tsv", sep="\t")
R = pd.read_csv(RES / "ratio_to_nk.tsv", sep="\t")
A = pd.read_csv(RES / "aida_s1pr5_all.tsv", sep="\t")
P = pd.read_csv(RES / "proteome_s1pr5.tsv", sep="\t")
C = pd.read_csv(RES / "input_counts.tsv", sep="\t").set_index("key").value
N = {}


def v(ds, ct, g, col="value"):
    s = L[(L.dataset == ds) & (L.celltype == ct) & (L.gene == g)]
    assert len(s) == 1, (ds, ct, g)
    return float(s[col].iloc[0])


def r(x, d=1):
    return round(float(x), d)


HUMAN = ["HPA", "Monaco", "Schmiedel", "Haemopedia (human)", "AIDA", "OneK1K", "Hao"]
MOUSE = ["ImmGen RNA-seq", "ImmGen array", "Flu lung (mouse)"]
N["n_human_datasets"] = len(HUMAN)
N["n_mouse_datasets"] = len(MOUSE)
N["n_orthologs"] = int(C["n_orthologs"])

# ratio of non-classical monocytes to NK cells
nc = R[R.celltype == "non-classical monocyte"].set_index("dataset")
for ds, key in [("HPA", "hpa"), ("Monaco", "monaco"), ("Schmiedel", "schmiedel"), ("Haemopedia (human)", "haemo"),
                ("AIDA", "aida"), ("OneK1K", "onek1k"), ("Hao", "hao"), ("ImmGen RNA-seq", "immgen"),
                ("ImmGen array", "array"), ("Flu lung (mouse)", "flu")]:
    N[f"{key}_ncmo_ratio"] = r(nc.at[ds, "ratio"], 4 if ds in HUMAN else 2)
    N[f"{key}_ncmo_s1pr5"] = r(nc.at[ds, "s1pr5"], 1)
    N[f"{key}_nk_s1pr5"] = r(nc.at[ds, "nk_s1pr5"], 1)
h = nc.loc[HUMAN]
m = nc.loc[MOUSE]
N["human_ncmo_ratio_min"] = r(h.ratio.min(), 4)
N["human_ncmo_ratio_max"] = r(h.ratio.max(), 3)
N["human_ncmo_pct_max"] = r(100 * h.ratio.max(), 1)
N["mouse_ncmo_ratio_min"] = r(m.ratio.min(), 2)
N["mouse_ncmo_ratio_max"] = r(m.ratio.max(), 2)
allh = R[R.species == "human"]
N["human_mono_ratio_max"] = r(allh.ratio.max(), 3)
N["human_mono_pct_max"] = r(100 * allh.ratio.max(), 1)
N["monaco_intmo_ratio"] = r(R[(R.dataset == "Monaco") & (R.celltype == "intermediate monocyte")].ratio.iloc[0], 3)
cm = R[(R.species == "mouse") & (R.celltype == "classical monocyte")].set_index("dataset")
N["mouse_cmo_ratio_min"] = r(cm.ratio.min(), 2)
N["mouse_cmo_ratio_max"] = r(cm.ratio.max(), 2)
N["immgen_cmo_s1pr5"] = r(cm.at["ImmGen RNA-seq", "s1pr5"], 1)
N["flu_cmo_s1pr5"] = r(cm.at["Flu lung (mouse)", "s1pr5"], 1)
N["array_cmo_s1pr5"] = r(cm.at["ImmGen array", "s1pr5"], 0)
N["array_ncmo_s1pr5_int"] = r(nc.at["ImmGen array", "s1pr5"], 0)
N["array_nk_s1pr5_int"] = r(nc.at["ImmGen array", "nk_s1pr5"], 0)
N["mouse_nc_over_c_min"] = r(min(nc.at[d, "s1pr5"] / cm.at[d, "s1pr5"] for d in MOUSE), 1)
N["mouse_nc_over_c_max"] = r(max(nc.at[d, "s1pr5"] / cm.at[d, "s1pr5"] for d in MOUSE), 1)

# percentile ranks in non-classical monocytes
rk = lambda ds, g, ct="non-classical monocyte": v(ds, ct, g, "pct_rank")
N["human_ncmo_rank_min"] = r(min(rk(d, "S1PR5") for d in HUMAN), 2)
N["human_ncmo_rank_max"] = r(max(rk(d, "S1PR5") for d in HUMAN), 2)
N["mouse_ncmo_rank_min"] = r(min(rk(d, "S1PR5") for d in MOUSE), 2)
N["mouse_ncmo_rank_max"] = r(max(rk(d, "S1PR5") for d in MOUSE), 2)
N["human_nk_rank_min"] = r(min(rk(d, "S1PR5", "NK") for d in HUMAN), 2)
N["mouse_nk_rank_min"] = r(min(rk(d, "S1PR5", "NK") for d in MOUSE), 2)
N["marker_nr4a1_rank_min"] = r(min(rk(d, "NR4A1") for d in HUMAN + MOUSE), 2)
# lower bound for "at or above" wording: rounded down to the whole percentile
N["marker_nr4a1_rank_floor"] = float(np.floor(100 * min(rk(d, "NR4A1") for d in HUMAN + MOUSE)) / 100)

# single-cell detection
for ds, key in [("AIDA", "aida"), ("OneK1K", "onek1k"), ("Hao", "hao"), ("Flu lung (mouse)", "flu")]:
    N[f"{key}_ncmo_det_pct"] = r(100 * v(ds, "non-classical monocyte", "S1PR5", "frac_detected"), 1)
    N[f"{key}_nk_det_pct"] = r(100 * v(ds, "NK", "S1PR5", "frac_detected"), 0)
    N[f"{key}_ncmo_cells"] = int(v(ds, "non-classical monocyte", "S1PR5", "all_cells"))
    N[f"{key}_ncmo_donors"] = int(v(ds, "non-classical monocyte", "S1PR5", "donor_groups"))
N["sc_ncmo_donors_total"] = N["aida_ncmo_donors"] + N["onek1k_ncmo_donors"] + N["hao_ncmo_donors"]
N["sc_ncmo_all_donors_total"] = int(sum(v(ds, "non-classical monocyte", "S1PR5", "all_donors")
                                        for ds in ["AIDA", "OneK1K", "Hao"]))

# every AIDA cell type: S1PR5 is confined to cytotoxic lymphocytes
A = A.dropna(subset=["s1pr5_cpm"])
A = A[A.donor_groups >= 20]
N["aida_n_celltypes"] = len(A)
cyto = ["CD16+_NK", "CD8+_T_GZMB+", "CD4+_T_cyt", "gdT", "MAIT"]
N["aida_cyto_min"] = r(A.set_index("celltype").loc[cyto].s1pr5_cpm.min(), 0)
N["aida_cyto_max"] = r(A.set_index("celltype").loc[cyto].s1pr5_cpm.max(), 0)
my = A[A.celltype.isin(["CD14+_Monocyte", "CD16+_Monocyte", "Monocyte", "cDC2", "pDC"])]
N["aida_myeloid_max"] = r(my.s1pr5_cpm.max(), 1)

# protein (sorted cells of four donors)
for ct, key in [("MO.nonclassical", "prot_ncmo"), ("MO.classical", "prot_cmo"), ("MO.intermediate", "prot_imo"),
                ("NK.dim", "prot_nkdim"), ("T8.EMRA", "prot_t8emra")]:
    s = P[P.celltype == ct]
    N[f"{key}_samples"] = len(s)
    N[f"{key}_detected"] = int((s.S1PR5 > 0).sum())
nk_mean = P[P.celltype == "NK.dim"].S1PR5.mean()
ncp = P[(P.celltype == "MO.nonclassical") & (P.S1PR5 > 0)]
N["prot_ncmo_pos_over_nk"] = r(ncp.S1PR5.max() / nk_mean, 2) if len(ncp) else 0.0
N["prot_ncmo_mean_over_nk"] = r(P[P.celltype == "MO.nonclassical"].S1PR5.mean() / nk_mean, 2)
if len(ncp):
    prf_nk = P[P.celltype == "NK.dim"].PRF1.mean()
    N["prot_ncmo_pos_prf1_log10_over_nk"] = r(np.log10(max(ncp.PRF1.iloc[0], 1.0) / prf_nk), 1)
    # granulysin, a second marker of NK and cytotoxic T cells, in the same sample relative to the NK mean
    N["prot_ncmo_pos_gnly_over_nk"] = r(ncp.GNLY.iloc[0] / P[P.celltype == "NK.dim"].GNLY.mean(), 2)

# cohort sizes
for name in ["aida", "onek1k", "hao", "flu"]:
    N[f"{name}_donors"] = int(C[f"{name}_donors"])
    N[f"{name}_cells"] = int(C[f"{name}_cells"])

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
for k, x in sorted(N.items()):
    print(k, x)
