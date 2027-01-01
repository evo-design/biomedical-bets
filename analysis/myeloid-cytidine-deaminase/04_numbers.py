"""Collect every number shown on the page into numbers.json, from the tables in results/."""
import json

import numpy as np
import pandas as pd

from common import AN, IN, RES, orthologs

B = pd.read_csv(RES / "bulk_long.tsv", sep="\t")
T = pd.read_csv(RES / "tabula_muris_long.tsv", sep="\t")
ALL = pd.concat([B, T], ignore_index=True)


def r(x, d=3):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


def get(ds, ct, g):
    row = ALL[(ALL.dataset == ds) & (ALL.celltype == ct) & (ALL.gene == g)]
    assert len(row) == 1, (ds, ct, g, len(row))
    return row.iloc[0]


def entry(ds, ct, g, vd=1):
    row = get(ds, ct, g)
    e = {"value": r(row.value, vd), "rank": r(row.pct_rank), "n_universe": int(row.n_universe)}
    if "detection" in row and pd.notna(row.detection):
        e["detection"] = r(row.detection, 4)
        e["n_cells"] = int(row.n_cells)
    return e


HPA, MON, HH, LIN, LINH = ("HPA blood atlas", "Monaco sorted RNA-seq", "Haemopedia human RNA-seq", "Linsley 2014 RNA-seq",
                           "Linsley 2014 RNA-seq, healthy donors")
IMM, HM, ARR, GNF = "ImmGen ULI RNA-seq", "Haemopedia mouse RNA-seq", "ImmGen microarray", "GNF mouse atlas microarray"
TMM, TMS = "Tabula Muris FACS Marrow", "Tabula Muris FACS Spleen"

HUMAN = [(HPA, "neutrophil", "neutrophil"), (MON, "neutrophil", "neutrophil"), (HH, "Neut", "neutrophil"),
         (LINH, "Neutrophils", "neutrophil"),
         (HPA, "classical monocyte", "monocyte"), (MON, "classical monocyte", "monocyte"), (HH, "Mono", "monocyte"),
         (LINH, "Monocytes", "monocyte")]
# mouse sequencing datasets (RNA-seq and single cell); microarrays listed separately
MOUSE = [(IMM, "GN.BM", "neutrophil"), (IMM, "GN.Sp", "neutrophil"), (IMM, "GN.Thio.PC", "neutrophil"),
         (HM, "NeutBM", "neutrophil"), (HM, "NeutPB", "neutrophil"), (TMM, "granulocyte", "neutrophil"),
         (IMM, "Mo.6C+II-.Bl", "monocyte"), (IMM, "Mo.6C-II-.Bl", "monocyte"), (HM, "MonoBM", "monocyte"),
         (HM, "MonoPB", "monocyte"), (HM, "InfMono", "monocyte"), (TMM, "monocyte", "monocyte")]
MOUSE_ARRAY = [(ARR, "GN.BM", "neutrophil"), (ARR, "GN.Bl", "neutrophil"), (ARR, "GN.Thio.PC", "neutrophil"),
               (GNF, "granulocytes_mac1+gr1+", "neutrophil"),
               (ARR, "Mo.6C+II-.Bl", "monocyte"), (ARR, "Mo.6C-II-.Bl", "monocyte")]
CTRL = {"neutrophil": ("CSF3R", "Csf3r"), "monocyte": ("CSF1R", "Csf1r")}

N = {"universe_genes": int(len(orthologs())), "human": {}, "mouse": {}, "mouse_array": {}}
for key, items, gi in (("human", HUMAN, 0), ("mouse", MOUSE, 1), ("mouse_array", MOUSE_ARRAY, 1)):
    g = "CDA" if key == "human" else "Cda"
    for ds, ct, cls in items:
        e = entry(ds, ct, g, 1 if key != "mouse" else 2)
        e["class"] = cls
        e["control_gene"] = CTRL[cls][gi]
        e["control_rank"] = r(get(ds, ct, CTRL[cls][gi]).pct_rank)
        N[key].setdefault(ds, {})[ct] = e

hr = {cls: [N["human"][ds][ct]["rank"] for ds, ct, c in HUMAN if c == cls] for cls in CTRL}
N["human_summary"] = {"neutrophil_rank_min": min(hr["neutrophil"]), "neutrophil_rank_max": max(hr["neutrophil"]),
                      "monocyte_rank_min": min(hr["monocyte"]), "monocyte_rank_max": max(hr["monocyte"]),
                      "control_rank_min": min(N["human"][ds][ct]["control_rank"] for ds, ct, c in HUMAN)}
folds = [get(ds, n, "CDA").value / get(ds, m, "CDA").value for ds, n, m in
         ((HPA, "neutrophil", "classical monocyte"), (MON, "neutrophil", "classical monocyte"), (HH, "Neut", "Mono"),
          (LINH, "Neutrophils", "Monocytes"))]
N["human_summary"]["neutrophil_over_monocyte_min"], N["human_summary"]["neutrophil_over_monocyte_max"] = r(min(folds), 1), r(max(folds), 1)
N["human"]["linsley_all_donors"] = {ct: entry(LIN, ct, "CDA") for ct in ("Neutrophils", "Monocytes")}
N["human"]["linsley_n_per_celltype"] = int(get(LINH, "Neutrophils", "CDA").n_reps)
# every T, B, and NK cell population of the blood atlas and of human Haemopedia
HPA_LYMPH = ["MAIT T-cell", "NK-cell", "T-reg", "gdT-cell", "memory B-cell", "memory CD4 T-cell", "memory CD8 T-cell",
             "naive B-cell", "naive CD4 T-cell", "naive CD8 T-cell"]
HH_LYMPH = ["CD4T", "CD8T", "MemB", "NK", "NveB"]
lymph = [get(HPA, ct, "CDA").pct_rank for ct in HPA_LYMPH] + [get(HH, ct, "CDA").pct_rank for ct in HH_LYMPH]
N["human"]["lymphocyte_rank_max"] = r(max(lymph), 2)
N["human"]["hpa_lymphocyte_ntpm_max"] = r(max(get(HPA, ct, "CDA").value for ct in HPA_LYMPH), 1)

mr = [N["mouse"][ds][ct]["rank"] for ds, ct, c in MOUSE]
N["mouse_summary"] = {
    "n_populations": len(MOUSE), "rank_min": min(mr), "rank_max": max(mr),
    "immgen_neutrophil_cpm_max": max(N["mouse"][IMM][ct]["value"] for ds, ct, c in MOUSE if ds == IMM and c == "neutrophil"),
    "immgen_monocyte_cpm_min": min(N["mouse"][IMM][ct]["value"] for ds, ct, c in MOUSE if ds == IMM and c == "monocyte"),
    "immgen_monocyte_cpm_max": max(N["mouse"][IMM][ct]["value"] for ds, ct, c in MOUSE if ds == IMM and c == "monocyte"),
    "haemopedia_tpm_max": max(N["mouse"][HM][ct]["value"] for ds, ct, c in MOUSE if ds == HM),
    "tm_detection_max": max(N["mouse"][TMM][ct]["detection"] for ct in ("granulocyte", "monocyte")),
    "control_rank_min": min(N["mouse"][ds][ct]["control_rank"] for ds, ct, c in MOUSE),
}
# range over every ImmGen microarray neutrophil (GN.) and monocyte (Mo.) population, the set plotted in Fig. 1B
arr_my = B[(B.dataset == ARR) & (B.gene == "Cda") & B.celltype.str.match(r"^(GN|Mo)\.")]
N["mouse_summary"]["immgen_array_rank_min"] = r(arr_my.pct_rank.min())
N["mouse_summary"]["immgen_array_rank_max"] = r(arr_my.pct_rank.max())
N["mouse_summary"]["immgen_array_value_min"] = r(arr_my.value.min(), 0)
N["mouse_summary"]["immgen_array_value_max"] = r(arr_my.value.max(), 0)
N["mouse_summary"]["immgen_array_n_myeloid_populations"] = int(len(arr_my))

# Haemopedia mouse: mature and cultured immune populations, chosen by rule from the Haemopedia sample sheet. Every
# population whose cell_lineage is not a progenitor, erythroid, or megakaryocyte lineage, and whose description does not
# call it a progenitor (this drops the eosinophil progenitor); the populations with the most reads are erythroid and
# megakaryocyte progenitors and megakaryocytes.
hmc = B[(B.dataset == HM) & (B.gene == "Cda")]
hm_samples = pd.read_csv(IN / "haemopedia" / "GSE116177_Haemopedia-Mouse-RNASeq_samples.txt.gz", sep="\t",
                         usecols=["celltype", "cell Type Description", "cell_lineage"]).drop_duplicates("celltype")
NON_IMMUNE_LINEAGES = {"Multi Potential Progenitor", "Restricted Potential Progenitor", "Erythrocyte Lineage",
                       "Megakaryocyte Lineage"}
IMMUNE_HM = sorted(hm_samples.loc[~hm_samples.cell_lineage.isin(NON_IMMUNE_LINEAGES)
                                  & ~hm_samples["cell Type Description"].str.contains("rogenitor"), "celltype"])
assert set(IMMUNE_HM) <= set(hmc.celltype), sorted(set(IMMUNE_HM) - set(hmc.celltype))
N["haemopedia_mouse"] = {
    "n_immune_populations": len(IMMUNE_HM),
    "immune_tpm_max": r(hmc[hmc.celltype.isin(IMMUNE_HM)].value.max(), 2),
    "top_population": hmc.sort_values("value").iloc[-1].celltype,
    "top_tpm": r(hmc.value.max(), 1),
}
# Detectability controls: populations and tissues where the mouse data do detect Cda
N["mouse_controls"] = {
    "immgen_lec": entry(IMM, "LEC.SLN", "Cda"), "immgen_bec": entry(IMM, "BEC.SLN", "Cda"),
    "haemopedia_megtpo": entry(HM, "MegTPO", "Cda"),
    "immgen_array_lec": entry(ARR, "LEC.SLN", "Cda", 0),
    "gnf_kidney": entry(GNF, "kidney", "Cda", 0), "gnf_small_intestine": entry(GNF, "intestine_small", "Cda", 0),
    "gnf_liver": entry(GNF, "liver", "Cda", 0),
}
mac = B[(B.dataset == GNF) & (B.gene == "Cda") & B.celltype.str.startswith("macrophage")]
N["mouse_controls"]["gnf_macrophage_rank_max"] = r(mac.pct_rank.max())
N["mouse_controls"]["gnf_n_macrophage"] = int(len(mac))
# ImmGen microarray background: B and T cell signal of the Cda probe
bt = B[(B.dataset == ARR) & (B.gene == "Cda") & B.celltype.isin(["B.Fo.Sp", "T.4Nve.Sp", "T.8Nve.Sp"])]
N["mouse_controls"]["immgen_array_bt"] = {ct: r(v, 0) for ct, v in zip(bt.celltype, bt.value)}
allarr = B[(B.dataset == ARR) & (B.gene == "Cda")]
N["mouse_controls"]["immgen_array_median_all"] = r(allarr.value.median(), 0)
N["mouse_controls"]["immgen_array_n_populations"] = int(len(allarr))

PAIRS = {"Neut": "NeutPB", "Mono": "MonoPB", "NK": "NK", "CD4T": "CD4T", "CD8T": "CD8T"}
N["haemopedia_pairs"] = {}
for h, m in PAIRS.items():
    a, b = get(HH, h, "CDA"), get(HM, m, "Cda")
    N["haemopedia_pairs"][h] = {"mouse_population": m, "human_rpkm": r(a.value, 1), "human_rank": r(a.pct_rank),
                                "mouse_tpm": r(b.value, 2), "mouse_rank": r(b.pct_rank)}
N["dataset_sizes"] = {ds: int(ALL[ALL.dataset == ds].celltype.nunique()) for ds in (HPA, MON, HH, HM, IMM, ARR, GNF)}
tmc = T[(T.gene == "Cda") & (T.dataset == TMM)]
N["tabula_muris"] = {"marrow_n_celltypes": int(len(tmc)), "marrow_n_cells": int(tmc.n_cells.sum()),
                     "marrow_rank_max": r(tmc.pct_rank.max()), "marrow_detection_max": r(tmc.detection.max(), 3)}

(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
