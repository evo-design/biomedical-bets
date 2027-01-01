"""Collect every number shown on the page into numbers.json, and write results/ratio_to_nk.tsv and
results/rank_contrast.tsv (the tables behind Fig. 1D and 1E). Reads only results/ (expression_long.tsv and
cohort_counts.json from 03_tables.py)."""
import json

import numpy as np
import pandas as pd

from common import AN, RES

L = pd.read_csv(RES / "expression_long.tsv", sep="\t")
CC = json.load(open(RES / "cohort_counts.json"))  # written by 03_tables.py
HUMAN = ["HPA", "Monaco", "Schmiedel", "Haemopedia (human)", "GSE60424", "AIDA", "OneK1K", "Hao"]
MOUSE = ["ImmGen RNA-seq", "ImmGen array", "Haemopedia (mouse)"]
SC = ["AIDA", "OneK1K", "Hao"]
# cell types compared with NK cells (bulk CD4 and CD8 T cells stand in where a dataset has no naive T-cell sort)
CMP = ["neutrophil", "classical monocyte", "non-classical monocyte", "naive CD4 T", "naive CD8 T", "Treg", "CD4 T", "CD8 T"]
ROW = {"neutrophil": "Neutrophils", "classical monocyte": "Classical monocytes",
       "non-classical monocyte": "Non-classical monocytes", "naive CD4 T": "CD4 T cells", "CD4 T": "CD4 T cells",
       "naive CD8 T": "CD8 T cells", "CD8 T": "CD8 T cells", "Treg": "Regulatory T cells", "NK": "NK cells"}
CONTRAST = ["neutrophil", "classical monocyte", "naive CD4 T", "naive CD8 T", "Treg", "CD4 T", "CD8 T"]

v = lambda ds, ct, g, col="value": float(L[(L.dataset == ds) & (L.celltype == ct) & (L.gene == g)][col].iloc[0])
r1 = L[L.gene == "RAMP1"]

# Fig. 1E: RAMP1 in each human cell type as a fraction of the same dataset's NK cells
rat = []
for ds in HUMAN:
    nk = v(ds, "NK", "RAMP1")
    for ct in CMP:
        s = r1[(r1.dataset == ds) & (r1.celltype == ct)]
        if len(s):
            rat.append(dict(dataset=ds, celltype=ct, row=ROW[ct], ramp1=float(s.value.iloc[0]), nk=nk,
                            ratio=float(s.value.iloc[0]) / nk))
rat = pd.DataFrame(rat)
rat.to_csv(RES / "ratio_to_nk.tsv", sep="\t", index=False, float_format="%.6g")

# Fig. 1D: percentile rank of RAMP1/Ramp1 in each cell type, every dataset
rk = r1[r1.celltype.isin(CONTRAST + ["NK", "non-classical monocyte"])][["dataset", "species", "celltype", "pct_rank"]]
rk = rk.assign(row=rk.celltype.map(ROW)).dropna(subset=["pct_rank"])
rk.to_csv(RES / "rank_contrast.tsv", sep="\t", index=False, float_format="%.6g")
cont = rk[rk.celltype.isin(CONTRAST)]
mouse_min = cont[cont.species == "mouse"].pct_rank.min()
human_max = cont[cont.species == "human"].pct_rank.max()

# marker genes as positive controls for the rank scale (each cell type's own marker)
MARK = {"neutrophil": "CSF3R", "classical monocyte": "CSF1R", "naive CD4 T": "CCR7", "naive CD8 T": "CCR7",
        "Treg": "FOXP3", "NK": "NKG7"}
mk = pd.concat([L[(L.celltype == ct) & (L.gene == g)] for ct, g in MARK.items()])
mk = mk[mk.dataset.isin(HUMAN + MOUSE)]

N = {}
put = lambda k, x, nd=None: N.__setitem__(k, round(float(x), nd) if nd is not None else x)
# mouse levels (ImmGen RNA-seq, CPM)
for ct, key in [("neutrophil", "gn"), ("classical monocyte", "cmo"), ("naive CD4 T", "cd4n"), ("naive CD8 T", "cd8n"),
                ("Treg", "treg"), ("cDC1", "cdc1"), ("neutrophil (elicited)", "gn_thio")]:
    put(f"immgen_ramp1_{key}", v("ImmGen RNA-seq", ct, "RAMP1"), 1)
    put(f"immgen_calcrl_{key}", v("ImmGen RNA-seq", ct, "CALCRL"), 1)
put("immgen_ramp1_nk_cd27pos", v("ImmGen RNA-seq", "NK", "RAMP1"), 2)
put("immgen_ramp1_nk_cd27neg", v("ImmGen RNA-seq", "NK (CD27-)", "RAMP1"), 2)
put("immgen_ramp1_nk_mean", np.mean([v("ImmGen RNA-seq", "NK", "RAMP1"), v("ImmGen RNA-seq", "NK (CD27-)", "RAMP1")]), 1)
put("immgen_calcrl_nk_min", min(v("ImmGen RNA-seq", "NK", "CALCRL"), v("ImmGen RNA-seq", "NK (CD27-)", "CALCRL")), 1)
put("immgen_calcrl_nk_max", max(v("ImmGen RNA-seq", "NK", "CALCRL"), v("ImmGen RNA-seq", "NK (CD27-)", "CALCRL")), 1)
put("immgen_rank_gn_thio", v("ImmGen RNA-seq", "neutrophil (elicited)", "RAMP1", "pct_rank"), 2)
put("haemo_mouse_ramp1_infmono_rank", v("Haemopedia (mouse)", "inflammatory monocyte", "RAMP1", "pct_rank"), 2)
put("haemo_mouse_ramp1_gn", v("Haemopedia (mouse)", "neutrophil", "RAMP1"), 1)
put("haemo_mouse_ramp1_nk", v("Haemopedia (mouse)", "NK", "RAMP1"), 1)
# rank contrast
put("mouse_rank_min", mouse_min, 2)
put("human_rank_max", human_max, 2)
put("mouse_rank_max", cont[cont.species == "mouse"].pct_rank.max(), 2)
put("human_rank_min", cont[cont.species == "human"].pct_rank.min(), 2)
put("human_nk_rank_min", rk[(rk.species == "human") & (rk.celltype == "NK")].pct_rank.min(), 2)
put("human_nk_rank_max", rk[(rk.species == "human") & (rk.celltype == "NK")].pct_rank.max(), 2)
put("marker_rank_min", mk.pct_rank.min(), 2)
put("n_human_datasets", len(HUMAN))
put("n_orthologs", CC["n_orthologs"])
put("n_mouse_datasets", len(MOUSE))
# human levels (HPA blood atlas, nTPM)
for ct, key in [("NK", "nk"), ("neutrophil", "gn"), ("classical monocyte", "cmo"), ("naive CD4 T", "cd4n"),
                ("naive CD8 T", "cd8n"), ("Treg", "treg"), ("myeloid DC", "mdc")]:
    put(f"hpa_ramp1_{key}", v("HPA", ct, "RAMP1"), 1)
    put(f"hpa_calcrl_{key}", v("HPA", ct, "CALCRL"), 1)
# neutrophils in the four human datasets that sorted them
for ds, key in [("HPA", "hpa"), ("Monaco", "monaco"), ("Haemopedia (human)", "haemo"), ("GSE60424", "gse60424")]:
    put(f"gn_ratio_{key}", rat[(rat.dataset == ds) & (rat.celltype == "neutrophil")].ratio.iloc[0], 3)
    put(f"gn_ramp1_{key}", v(ds, "neutrophil", "RAMP1"), 2)
    put(f"nk_ramp1_{key}", v(ds, "NK", "RAMP1"), 1)
put("gse60424_cmo_ramp1", v("GSE60424", "classical monocyte", "RAMP1"), 2)
put("gse60424_n_healthy", int(v("GSE60424", "NK", "RAMP1", "donor_groups")))
# ratios to NK
put("ratio_max_all", rat.ratio.max(), 4)
top = rat.loc[rat.ratio.idxmax()]
N["ratio_max_all_where"] = f"{top.dataset} {top.celltype}"
put("ratio_max_sc", rat[rat.dataset.isin(SC)].ratio.max(), 4)
put("ratio_min_sc", rat[rat.dataset.isin(SC)].ratio.min(), 3)
for ds, key in [("AIDA", "aida"), ("OneK1K", "onek1k"), ("Hao", "hao")]:
    s = rat[rat.dataset == ds].set_index("celltype").ratio
    for ct, k2 in [("classical monocyte", "cmo"), ("non-classical monocyte", "ncmo"), ("naive CD4 T", "cd4n"),
                   ("naive CD8 T", "cd8n"), ("Treg", "treg")]:
        put(f"ratio_{key}_{k2}", s[ct], 4)
    put(f"{key}_nk_ramp1", v(ds, "NK", "RAMP1"), 1)
    put(f"{key}_nk_calcrl", v(ds, "NK", "CALCRL"), 2)
    put(f"{key}_nk_calcr", v(ds, "NK", "CALCR"), 2)
    put(f"{key}_nk_ramp1_det_pct", 100 * v(ds, "NK", "RAMP1", "frac_detected"), 1)
    put(f"{key}_nk_calcrl_det_pct", 100 * v(ds, "NK", "CALCRL", "frac_detected"), 2)
    put(f"{key}_nkbright_ramp1", v(ds, "NK CD56bright", "RAMP1"), 1)
    put(f"{key}_donors_nk", int(v(ds, "NK", "RAMP1", "all_donors")))
    put(f"{key}_cdc2_calcrl_pooled", v(ds, "cDC2", "CALCRL", "pooled_cpm"), 1)
    put(f"{key}_cmo_calcrl_pooled", v(ds, "classical monocyte", "CALCRL", "pooled_cpm"), 1)
    put(f"{key}_cmo_ramp1_pooled", v(ds, "classical monocyte", "RAMP1", "pooled_cpm"), 2)
    put(f"{key}_cdc2_ramp1_pooled", v(ds, "cDC2", "RAMP1", "pooled_cpm"), 1)
    put(f"{key}_pdc_calcrl_pooled", v(ds, "pDC", "CALCRL", "pooled_cpm"), 1)
    put(f"{key}_pdc_ramp1_pooled", v(ds, "pDC", "RAMP1", "pooled_cpm"), 1)
    put(f"{key}_cdc1_ramp1_pooled", v(ds, "cDC1", "RAMP1", "pooled_cpm"), 1)
    put(f"{key}_cdc1_calcrl_pooled", v(ds, "cDC1", "CALCRL", "pooled_cpm"), 1)
    put(f"{key}_cdc1_ramp1_det_pct", 100 * v(ds, "cDC1", "RAMP1", "frac_detected"), 1)
    put(f"{key}_cdc1_calcrl_det_pct", 100 * v(ds, "cDC1", "CALCRL", "frac_detected"), 1)
    put(f"{key}_cdc1_cells", int(v(ds, "cDC1", "RAMP1", "all_cells")))
    put(f"{key}_nk_ramp1_pooled", v(ds, "NK", "RAMP1", "pooled_cpm"), 1)
    put(f"{key}_nk_calcrl_pooled", v(ds, "NK", "CALCRL", "pooled_cpm"), 2)
# circulating stem and progenitor cells, a rare group outside the compared mature types (labeled in OneK1K and Hao)
for ds, key in [("OneK1K", "onek1k"), ("Hao", "hao")]:
    put(f"{key}_hspc_ramp1_pooled", v(ds, "HSPC", "RAMP1", "pooled_cpm"), 1)
    put(f"{key}_hspc_calcrl_pooled", v(ds, "HSPC", "CALCRL", "pooled_cpm"), 1)
    put(f"{key}_hspc_ramp1_det_pct", 100 * v(ds, "HSPC", "RAMP1", "frac_detected"), 1)
    put(f"{key}_hspc_calcrl_det_pct", 100 * v(ds, "HSPC", "CALCRL", "frac_detected"), 1)
    put(f"{key}_hspc_cells", int(v(ds, "HSPC", "RAMP1", "all_cells")))
for name in ["aida", "onek1k", "hao"]:
    put(f"{name}_donors", CC[f"{name}_donors"])
    put(f"{name}_cells", CC[f"{name}_cells"])
put("sc_donors_total", N["aida_donors"] + N["onek1k_donors"] + N["hao_donors"])
# activated naive T cells (Schmiedel, TPM)
put("schmiedel_act_cd4_ramp1", v("Schmiedel", "activated naive CD4 T", "RAMP1"), 1)
put("schmiedel_act_cd8_ramp1", v("Schmiedel", "activated naive CD8 T", "RAMP1"), 1)
put("schmiedel_nk_ramp1", v("Schmiedel", "NK", "RAMP1"), 1)
# NK lack CALCRL and CALCR across datasets
nkc = L[(L.celltype == "NK") & (L.gene == "CALCRL") & L.dataset.isin(["AIDA", "OneK1K", "Hao", "GSE60424"])]
put("nk_calcrl_cpm_min", nkc.value.min(), 2)
put("nk_calcrl_cpm_max", nkc.value.max(), 2)
nkr = L[(L.celltype == "NK") & (L.gene == "CALCR") & L.dataset.isin(HUMAN)]
put("nk_calcr_max", nkr.value.max(), 2)
# NK CALCRL in the sorted-cell datasets with TPM-type units, and the two NK populations with more CALCRL
nkt = L[(L.celltype == "NK") & (L.gene == "CALCRL") & L.dataset.isin(["HPA", "Monaco", "Schmiedel"])]
put("nk_calcrl_tpm_max", nkt.value.max(), 1)
put("haemo_nk_calcrl", v("Haemopedia (human)", "NK", "CALCRL"), 1)
put("haemo_cmo_calcrl", v("Haemopedia (human)", "classical monocyte", "CALCRL"), 1)
put("aida_nkbright_calcrl", v("AIDA", "NK CD56bright", "CALCRL"), 1)
put("aida_nkbright_calcrl_det_pct", 100 * v("AIDA", "NK CD56bright", "CALCRL", "frac_detected"), 1)
put("aida_cmo_calcrl", v("AIDA", "classical monocyte", "CALCRL"), 1)
# T cells outside the naive and regulatory comparison: single-cell gamma-delta, cytotoxic CD4, and effector CD8 T
# cells, and HPA memory T cells, each as a fraction of the same dataset's NK cells
EXTRA = {"gd T": "gdt", "cytotoxic CD4 T": "cd4cyt", "effector CD8 T": "cd8eff"}
ext = []
for ds in SC:
    nk = v(ds, "NK", "RAMP1")
    for ct in EXTRA:
        ext.append(dict(dataset=ds, celltype=ct, ratio=v(ds, ct, "RAMP1") / nk))
ext = pd.DataFrame(ext)
for ct, key in EXTRA.items():
    put(f"ratio_sc_{key}_min", ext[ext.celltype == ct].ratio.min(), 3)
    put(f"ratio_sc_{key}_max", ext[ext.celltype == ct].ratio.max(), 3)
put("ratio_sc_extra_max", ext.ratio.max(), 3)
top = ext.loc[ext.ratio.idxmax()]
N["ratio_sc_extra_max_where"] = f"{top.dataset} {top.celltype}"
put("hpa_ramp1_cd4m", v("HPA", "memory CD4 T", "RAMP1"), 1)
put("hpa_ramp1_cd8m", v("HPA", "memory CD8 T", "RAMP1"), 1)
# human RAMP2 and RAMP3 in blood cells (other CGRP-responsive receptors need them)
r23 = L[L.gene.isin(["RAMP2", "RAMP3"]) & L.dataset.isin(SC) & L.celltype.isin(CMP)]
put("sc_ramp23_max_cpm", r23.value.max(), 1)

with open(AN / "numbers.json", "w") as fh:
    json.dump(dict(sorted(N.items())), fh, indent=1)
print(json.dumps(dict(sorted(N.items())), indent=1))
