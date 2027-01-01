"""Collect every number shown on the page into numbers.json, from the tables written by 03_tables.py (results/ only).

Also writes results/classical_monocyte_ranks.tsv (ASGR1 and ASGR2 in classical monocytes of every dataset, with the
marker-gene control), which the figure reads.
"""
import json

import numpy as np
import pandas as pd

from common import AN, RES

L = pd.read_csv(RES / "expression_long.tsv", sep="\t")
M = pd.read_csv(RES / "mouse_myeloid.tsv", sep="\t")
B = pd.read_csv(RES / "contrast_background.tsv", sep="\t")
C = pd.read_csv(RES / "cortada_counts.tsv", sep="\t")
P = pd.read_csv(RES / "hpa_liver_ihc.tsv", sep="\t")
N = {}


def v(ds, ct, g, col="value"):
    s = L[(L.dataset == ds) & (L.celltype == ct) & (L.gene == g)]
    assert len(s) == 1, (ds, ct, g)
    return float(s[col].iloc[0])


def r(x, d=1):
    return round(float(x), d)


HUMAN = ["HPA", "Monaco", "Schmiedel", "Haemopedia (human)", "GSE60424", "AIDA", "OneK1K", "Hao"]
MOUSE = ["ImmGen RNA-seq", "ImmGen array", "Haemopedia (mouse)", "Cortada (mouse)"]
N["n_human_datasets"] = len(HUMAN)
N["n_mouse_datasets"] = len(MOUSE)
N["n_orthologs"] = int(pd.read_csv(RES / "sizes.tsv", sep="\t", index_col="key").at["n_orthologs", "value"])

# classical monocytes: ranks in every dataset
rows = []
for ds in HUMAN + MOUSE:
    sp = "human" if ds in HUMAN else "mouse"
    rows.append(dict(dataset=ds, species=sp,
                     ASGR1=v(ds, "classical monocyte", "ASGR1"), ASGR2=v(ds, "classical monocyte", "ASGR2"),
                     ASGR1_rank=v(ds, "classical monocyte", "ASGR1", "pct_rank"),
                     ASGR2_rank=v(ds, "classical monocyte", "ASGR2", "pct_rank"),
                     CD14_rank=v(ds, "classical monocyte", "CD14", "pct_rank"),
                     CSF1R_rank=v(ds, "classical monocyte", "CSF1R", "pct_rank")))
R = pd.DataFrame(rows)
R.to_csv(RES / "classical_monocyte_ranks.tsv", sep="\t", index=False, float_format="%.6g")
h, m = R[R.species == "human"], R[R.species == "mouse"]
N["human_asgr1_rank_min"] = r(h.ASGR1_rank.min(), 2)
N["human_asgr1_rank_max"] = r(h.ASGR1_rank.max(), 2)
N["human_asgr2_rank_min"] = r(h.ASGR2_rank.min(), 2)
N["human_asgr2_rank_max"] = r(h.ASGR2_rank.max(), 2)
N["mouse_asgr1_rank_min"] = r(m.ASGR1_rank.min(), 2)
N["mouse_asgr1_rank_max"] = r(m.ASGR1_rank.max(), 2)
N["mouse_asgr2_rank_min"] = r(m.ASGR2_rank.min(), 2)
N["mouse_asgr2_rank_max"] = r(m.ASGR2_rank.max(), 2)
N["marker_csf1r_rank_min"] = r(R.CSF1R_rank.min(), 2)
N["marker_csf1r_pctile_floor"] = int(np.floor(100 * R.CSF1R_rank.min()))   # lowest percentile, rounded down
N["marker_cd14_rank_min_human"] = r(h.CD14_rank.min(), 2)
N["marker_cd14_rank_min_mouse"] = r(m.CD14_rank.min(), 2)

# levels
for key, ds, ct in [("hpa_cmo", "HPA", "classical monocyte"), ("hpa_ncmo", "HPA", "non-classical monocyte"),
                    ("hpa_mdc", "HPA", "myeloid DC"), ("hpa_neut", "HPA", "neutrophil"), ("hpa_nk", "HPA", "NK"),
                    ("monaco_cmo", "Monaco", "classical monocyte"), ("gse60424_cmo", "GSE60424", "classical monocyte"),
                    ("haemo_cmo", "Haemopedia (human)", "classical monocyte")]:
    N[f"{key}_asgr1"] = r(v(ds, ct, "ASGR1"))
    N[f"{key}_asgr2"] = r(v(ds, ct, "ASGR2"))
for key, ds in [("aida", "AIDA"), ("onek1k", "OneK1K"), ("hao", "Hao")]:
    for g in ["ASGR1", "ASGR2"]:
        N[f"{key}_cmo_{g.lower()}"] = r(v(ds, "classical monocyte", g))
        N[f"{key}_cmo_{g.lower()}_det_pct"] = r(100 * v(ds, "classical monocyte", g, "frac_detected"), 0)
        N[f"{key}_cdc2_{g.lower()}"] = r(v(ds, "cDC2", g))
    N[f"{key}_cmo_donors"] = int(v(ds, "classical monocyte", "ASGR1", "donor_groups"))
    N[f"{key}_cmo_cells"] = int(v(ds, "classical monocyte", "ASGR1", "all_cells"))
    N[f"{key}_cmo_alb"] = r(v(ds, "classical monocyte", "ALB"), 2)
N["sc_cmo_alb_max"] = max(N["aida_cmo_alb"], N["onek1k_cmo_alb"], N["hao_cmo_alb"])
N["sc_cmo_donors_total"] = N["aida_cmo_donors"] + N["onek1k_cmo_donors"] + N["hao_cmo_donors"]
# ASGR2 falls in non-classical monocytes
ncm = [v(ds, "non-classical monocyte", "ASGR2", "pct_rank") for ds in HUMAN
       if ((L.dataset == ds) & (L.celltype == "non-classical monocyte")).any()]
N["human_ncmo_asgr2_rank_max"] = r(max(ncm), 2)
N["human_ncmo_asgr2_rank_min"] = r(min(ncm), 2)
N["n_human_ncmo_datasets"] = len(ncm)

# mouse levels
N["immgen_cmo_asgr1"] = r(v("ImmGen RNA-seq", "classical monocyte", "ASGR1"), 2)
N["immgen_cmo_asgr2"] = r(v("ImmGen RNA-seq", "classical monocyte", "ASGR2"), 2)
N["haemo_mouse_cmo_asgr1"] = r(v("Haemopedia (mouse)", "classical monocyte", "ASGR1"), 2)
N["haemo_mouse_cmo_asgr2"] = r(v("Haemopedia (mouse)", "classical monocyte", "ASGR2"), 2)
N["mouse_myeloid_n"] = len(M)
N["mouse_myeloid_n_immgen_rnaseq"] = int((M.dataset == "ImmGen RNA-seq").sum())
N["mouse_myeloid_n_immgen_array"] = int((M.dataset == "ImmGen array").sum())
N["mouse_myeloid_n_haemo"] = int((M.dataset == "Haemopedia (mouse)").sum())
N["mouse_myeloid_asgr1_rank_max"] = r(M.Asgr1_rank.max(), 2)
N["mouse_myeloid_asgr2_rank_max"] = r(M.Asgr2_rank.max(), 2)
N["mouse_myeloid_both_ge_060"] = int(((M.Asgr1_rank >= 0.6) & (M.Asgr2_rank >= 0.6)).sum())
N["mouse_myeloid_asgr1_ge_050"] = int((M.Asgr1_rank >= 0.5).sum())

# mouse atlas with hepatocytes (Cortada et al. 2024)
c = C.set_index(["celltype", "symbol"])
N["cortada_bl_mono_cells"] = int(c.loc[("classical monocyte", "Asgr1"), "cells"])
N["cortada_bl_mono_asgr1_umis"] = int(c.loc[("classical monocyte", "Asgr1"), "umis"])
N["cortada_bl_mono_asgr2_umis"] = int(c.loc[("classical monocyte", "Asgr2"), "umis"])
N["cortada_bl_mono_asgr2_det_pct"] = r(100 * c.loc[("classical monocyte", "Asgr2"), "cells_detected"] /
                                       c.loc[("classical monocyte", "Asgr2"), "cells"], 1)
N["cortada_bl_mono_donor_groups"] = int(v("Cortada (mouse)", "classical monocyte", "ASGR1", "all_donors"))
N["cortada_hep_cells"] = int(c.loc[("hepatocyte", "Asgr1"), "cells"])
N["cortada_hep_asgr1"] = r(v("Cortada (mouse)", "hepatocyte", "ASGR1"), 0)
N["cortada_hep_asgr2"] = r(v("Cortada (mouse)", "hepatocyte", "ASGR2"), 0)
N["cortada_hep_asgr1_det_pct"] = r(100 * c.loc[("hepatocyte", "Asgr1"), "cells_detected"] /
                                   c.loc[("hepatocyte", "Asgr1"), "cells"], 0)
N["cortada_hep_asgr1_rank"] = r(v("Cortada (mouse)", "hepatocyte", "ASGR1", "pct_rank"), 2)
N["cortada_livmono_asgr1"] = r(v("Cortada (mouse)", "monocyte (liver)", "ASGR1"), 0)
N["cortada_livmono_alb"] = r(v("Cortada (mouse)", "monocyte (liver)", "ALB"), 0)
N["cortada_livmono_cells"] = int(c.loc[("monocyte (liver)", "Asgr1"), "cells"])
N["cortada_blood_cells_asgr1_umis_max"] = int(C[(C.symbol == "Asgr1") & C.label.str.endswith("| blood")].umis.max())

# background of human-minus-mouse rank differences in classical monocytes
B["ASGR1_pct"] = 100 * B.ASGR1_n_ge / B.n_genes
B["ASGR2_pct"] = 100 * B.ASGR2_n_ge / B.n_genes
b = B.set_index(["human", "mouse"])
N["bg_n_pairs"] = len(B)
N["bg_onek1k_immgen_asgr1_n"] = int(b.loc[("OneK1K", "ImmGen RNA-seq"), "ASGR1_n_ge"])
N["bg_onek1k_immgen_n_genes"] = int(b.loc[("OneK1K", "ImmGen RNA-seq"), "n_genes"])
N["bg_onek1k_immgen_asgr2_n"] = int(b.loc[("OneK1K", "ImmGen RNA-seq"), "ASGR2_n_ge"])
N["bg_hpa_immgen_asgr1_n"] = int(b.loc[("HPA", "ImmGen RNA-seq"), "ASGR1_n_ge"])
N["bg_hpa_immgen_n_genes"] = int(b.loc[("HPA", "ImmGen RNA-seq"), "n_genes"])
sc = B[B.human.isin(["AIDA", "OneK1K", "Hao"]) & B.mouse.isin(["ImmGen RNA-seq", "Haemopedia (mouse)", "Cortada (mouse)"])]
N["bg_sc_asgr1_n_min"] = int(sc.ASGR1_n_ge.min())
N["bg_sc_asgr1_n_max"] = int(sc.ASGR1_n_ge.max())
N["bg_asgr1_pct_max"] = r(B.ASGR1_pct.max(), 2)
N["bg_asgr2_pct_max"] = r(B.ASGR2_pct.max(), 1)
N["bg_asgr1_pct_median"] = r(B.ASGR1_pct.median(), 2)

# HPA liver controls and protein
p = P.set_index(["source", "gene", "item"])
for g in ["ASGR1", "ASGR2"]:
    N[f"hpa_liver_{g.lower()}"] = r(p.loc[("HPA tissue consensus (nTPM)", g, "liver"), "value"])
    N[f"hpa_hep_{g.lower()}"] = r(p.loc[("HPA single-cell type (nCPM)", g, "hepatocytes"), "value"])
    N[f"hpa_scmono_{g.lower()}"] = r(p.loc[("HPA single-cell type (nCPM)", g, "monocytes"), "value"])
    N[f"hpa_scmono_hep_ratio_{g.lower()}"] = r(p.loc[("HPA single-cell type (nCPM)", g, "monocytes"), "value"] /
                                              p.loc[("HPA single-cell type (nCPM)", g, "hepatocytes"), "value"], 3)
N["hpa_scmac_asgr2"] = r(p.loc[("HPA single-cell type (nCPM)", "ASGR2", "macrophages"), "value"])
ihc = P[P.source.str.startswith("HPA IHC")]
blood_like = ihc[ihc.item.str.startswith(("Bone marrow", "Spleen", "Lymph node"))]
N["hpa_ihc_immune_detected"] = int((blood_like.level != "Not detected").sum())
N["hpa_ihc_immune_items"] = len(blood_like)

# cohort sizes (all cells and donors in each pseudobulk)
for z in pd.read_csv(RES / "sizes.tsv", sep="\t").itertuples():
    if z.key != "n_orthologs":
        N[z.key] = int(z.value)

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
for k, x in sorted(N.items()):
    print(k, x)
