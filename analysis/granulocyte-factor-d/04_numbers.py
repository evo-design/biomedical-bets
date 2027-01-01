"""Collect every number shown on the page into numbers.json, from the tables in results/."""
import json

import numpy as np
import pandas as pd

from common import AN, RES, orthologs

B = pd.read_csv(RES / "bulk_long.tsv", sep="\t")
P = pd.read_csv(RES / "protein_long.tsv", sep="\t")
HD = pd.read_csv(RES / "hpa_donor_cfd.tsv", sep="\t")


def r(x, d=3):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


def get(ds, ct, g):
    row = B[(B.dataset == ds) & (B.celltype == ct) & (B.gene == g)]
    assert len(row) == 1, (ds, ct, g, len(row))
    return row.iloc[0]


def entry(ds, ct, g, vd=1):
    row = get(ds, ct, g)
    return {"value": r(row.value, vd), "rank": r(row.pct_rank), "n_universe": int(row.n_universe)}


HPA, MON, HH, LIN, LINH = ("HPA blood atlas", "Monaco sorted RNA-seq", "Haemopedia human RNA-seq", "Linsley 2014 RNA-seq",
                           "Linsley 2014 RNA-seq, healthy donors")
IMM, HM, GNF = "ImmGen ULI RNA-seq", "Haemopedia mouse RNA-seq", "GNF mouse atlas microarray"

# Human sorted populations (dataset, cell type, class) and mouse counterparts
HUMAN = [(HPA, "neutrophil", "neutrophil"), (MON, "neutrophil", "neutrophil"), (HH, "Neut", "neutrophil"),
         (LIN, "Neutrophils", "neutrophil"),
         (HPA, "eosinophil", "eosinophil"), (HH, "Eo", "eosinophil"),
         (HPA, "basophil", "basophil"), (MON, "basophil", "basophil"),
         (HPA, "classical monocyte", "monocyte"), (MON, "classical monocyte", "monocyte"), (HH, "Mono", "monocyte"),
         (LIN, "Monocytes", "monocyte")]
MOUSE = [(IMM, "GN.BM", "neutrophil"), (IMM, "GN.Sp", "neutrophil"), (IMM, "GN.Thio.PC", "neutrophil"),
         (HM, "NeutBM", "neutrophil"), (HM, "NeutPB", "neutrophil"), (GNF, "granulocytes_mac1+gr1+", "neutrophil"),
         (IMM, "Eo.Sp", "eosinophil"), (IMM, "Eo.PC", "eosinophil"), (HM, "Eo", "eosinophil"),
         (IMM, "Ba.Sp", "basophil"), (IMM, "Baso.Nb.B7hi.Lung", "basophil"), (HM, "BasoBM", "basophil"),
         (HM, "BasoSpl", "basophil"),
         (IMM, "Mo.6C+II-.Bl", "monocyte"), (IMM, "Mo.6C-II-.Bl", "monocyte"), (HM, "MonoBM", "monocyte"),
         (HM, "MonoPB", "monocyte"), (HM, "InfMono", "monocyte")]
# marker that must be high in each class (positive control for the sorting and the dataset)
CTRL = {"neutrophil": ("CSF3R", "Csf3r"), "monocyte": ("CSF1R", "Csf1r"), "eosinophil": ("CCR3", "Ccr3"),
        "basophil": ("CPA3", "Cpa3")}

N = {"universe_genes": int(len(orthologs())), "human": {}, "mouse": {}}
for sp, items, gi in (("human", HUMAN, 0), ("mouse", MOUSE, 1)):
    g = "CFD" if sp == "human" else "Cfd"
    for ds, ct, cls in items:
        e = entry(ds, ct, g, 2 if sp == "mouse" else 1)
        e["class"] = cls
        e["control_gene"] = CTRL[cls][gi]
        e["control_rank"] = r(get(ds, ct, CTRL[cls][gi]).pct_rank)
        N[sp].setdefault(ds, {})[ct] = e

# Human summaries
hr = {cls: [N["human"][ds][ct]["rank"] for ds, ct, c in HUMAN if c == cls] for cls in CTRL}
N["human_summary"] = {f"{cls}_rank_min": min(v) for cls, v in hr.items()}
N["human_summary"].update({f"{cls}_rank_max": max(v) for cls, v in hr.items()})
N["human_summary"]["granulocyte_rank_min"] = min(hr["neutrophil"] + hr["eosinophil"] + hr["basophil"])
N["human_summary"]["n_neutrophil_datasets"] = len(hr["neutrophil"])
N["human_summary"]["control_rank_min"] = min(N["human"][ds][ct]["control_rank"] for ds, ct, c in HUMAN)
N["human"]["linsley_healthy"] = {ct: entry(LINH, ct, "CFD") for ct in ("Neutrophils", "Monocytes")}
lin_lymph = [get(LIN, ct, "CFD").pct_rank for ct in ("B-cells", "CD4", "CD8")]
N["human"]["linsley_lymphocyte_rank_min"], N["human"]["linsley_lymphocyte_rank_max"] = r(min(lin_lymph), 2), r(max(lin_lymph), 2)
N["human"]["linsley_n_per_celltype"] = int(get(LIN, "Neutrophils", "CFD").n_reps)
N["human"]["hpa_nonclassical_monocyte"] = entry(HPA, "non-classical monocyte", "CFD")
N["human"]["hpa_nk"] = entry(HPA, "NK-cell", "CFD")

# HPA donor samples
N["hpa_donors"] = {}
for ct in ("neutrophil", "eosinophil", "basophil", "classical monocyte", "NK-cell", "naive CD4 T-cell"):
    v = HD[HD["Immune cell"] == ct].nTPM
    N["hpa_donors"][ct] = {"n": int(len(v)), "min": r(v.min(), 1), "max": r(v.max(), 1), "mean": r(v.mean(), 1)}
N["hpa_donors"]["neutrophil_max_over_min"] = r(N["hpa_donors"]["neutrophil"]["max"] / N["hpa_donors"]["neutrophil"]["min"], 0)

# Mouse summaries: the ten blood, marrow, spleen, and peritoneal neutrophil and monocyte RNA-seq populations
nm = [(ds, ct) for ds, ct, c in MOUSE if c in ("neutrophil", "monocyte") and ds != GNF]
ranks = [N["mouse"][ds][ct]["rank"] for ds, ct in nm]
N["mouse_summary"] = {
    "n_neut_mono_rnaseq": len(nm), "neut_mono_rank_min": min(ranks), "neut_mono_rank_max": max(ranks),
    "immgen_neut_mono_cpm_max": max(N["mouse"][IMM][ct]["value"] for ds, ct in nm if ds == IMM),
    "haemopedia_neut_mono_tpm_max": max(N["mouse"][HM][ct]["value"] for ds, ct in nm if ds == HM),
    "gnf_granulocyte_rank": N["mouse"][GNF]["granulocytes_mac1+gr1+"]["rank"],
}
eb = [N["mouse"][ds][ct]["rank"] for ds, ct, c in MOUSE if c in ("eosinophil", "basophil")]
N["mouse_summary"]["eo_baso_rank_min"], N["mouse_summary"]["eo_baso_rank_max"] = min(eb), max(eb)
N["mouse_summary"]["n_eo_baso"] = len(eb)
allm = [N["mouse"][ds][ct]["rank"] for ds, ct, c in MOUSE]
N["mouse_summary"]["all_rank_max"] = max(allm)
N["mouse_summary"]["control_rank_min"] = min(N["mouse"][ds][ct]["control_rank"] for ds, ct, c in MOUSE)
# Detectability controls: Cfd where mice do make it
N["mouse_controls"] = {
    "immgen_adipose_macrophage": entry(IMM, "MF.AT", "Cfd"),
    "gnf_white_adipose": entry(GNF, "adipose_white", "Cfd", 0),
    "gnf_brown_adipose": entry(GNF, "adipose_brown", "Cfd", 0),
}
for k, ct in (("gnf_white_adipose", "adipose_white"), ("gnf_brown_adipose", "adipose_brown")):
    N["mouse_controls"][k]["rank"] = r(get(GNF, ct, "Cfd").pct_rank, 4)
mac = B[(B.dataset == GNF) & (B.gene == "Cfd") & B.celltype.str.startswith("macrophage")]
N["mouse_controls"]["gnf_macrophage_rank_max"] = r(mac.pct_rank.max())
other_mf = B[(B.dataset == IMM) & (B.gene == "Cfd") & B.celltype.str.startswith("MF.") & (B.celltype != "MF.AT")]
N["mouse_controls"]["immgen_other_macrophage_cpm_max"] = r(other_mf.value.max(), 2)
N["mouse_controls"]["immgen_n_other_macrophage"] = int(len(other_mf))
imm = B[(B.dataset == IMM) & (B.gene == "Cfd")].sort_values("value", ascending=False)
N["mouse_controls"]["immgen_top_population"] = imm.iloc[0].celltype
N["mouse_controls"]["immgen_second_population_cpm"] = r(imm.iloc[1].value, 2)

# Haemopedia matched populations (human, mouse blood where both exist)
PAIRS = {"Neut": "NeutPB", "Eo": "Eo", "Mono": "MonoPB", "NK": "NK", "CD4T": "CD4T", "CD8T": "CD8T"}
N["haemopedia_pairs"] = {}
for h, m in PAIRS.items():
    a, b = get(HH, h, "CFD"), get(HM, m, "Cfd")
    N["haemopedia_pairs"][h] = {"mouse_population": m, "human_rpkm": r(a.value, 1), "human_rank": r(a.pct_rank),
                                "mouse_tpm": r(b.value, 2), "mouse_rank": r(b.pct_rank)}

gaps = {h: N["haemopedia_pairs"][h]["human_rank"] - N["haemopedia_pairs"][h]["mouse_rank"] for h in ("Neut", "Eo", "Mono")}
N["haemopedia_myeloid_gap_min"], N["haemopedia_myeloid_gap_max"] = r(min(gaps.values()), 2), r(max(gaps.values()), 2)

# Protein
rk = P[(P.dataset == "Rieckmann 2017 proteome") & (P.gene == "CFD") & (P.celltype != "Library_single.shot")]
N["rieckmann"] = {}
for ct in ("Neutrophil", "Eosinophil", "Basophil", "MO.classical", "MO.intermediate", "MO.nonclassical", "NK.dim", "NK.bright"):
    row = rk[rk.celltype == ct].iloc[0]
    N["rieckmann"][ct] = {"n_quantified": int(row.n_quantified), "n_rep": int(row.n_rep), "rank": r(row.pct_rank),
                          "n_detected_proteins": int(row.n_detected)}
gran = {"Neutrophil", "Eosinophil", "Basophil"}
others = rk[~rk.celltype.isin(gran)]
N["rieckmann"]["n_populations"] = int(len(rk))
N["rieckmann"]["n_other_detected"] = int(others.pct_rank.notna().sum())
N["rieckmann"]["other_rank_max"] = r(others.pct_rank.max())
N["rieckmann"]["other_rank_max_population"] = others.loc[others.pct_rank.idxmax(), "celltype"]
eo_over_neut = rk[rk.celltype == "Eosinophil"].value.iloc[0] / rk[rk.celltype == "Neutrophil"].value.iloc[0]
N["rieckmann"]["eosinophil_over_neutrophil_ibaq"] = r(eo_over_neut, 1)
ctl = P[(P.dataset == "Rieckmann 2017 proteome") & (P.celltype == "Neutrophil")].set_index("gene").pct_rank
N["rieckmann"]["neutrophil_controls"] = {g: r(ctl[g]) for g in ("MPO", "ELANE", "PRG2", "EPX", "CLC")}

so = P[P.dataset == "Sollberger 2024 neutrophil proteome"]
h = so[(so.species == "human") & (so.gene == "CFD")].iloc[0]
m = so[(so.species == "mouse") & (so.gene == "CFD")]
me = so[(so.species == "mouse") & (so.gene == "ELANE")]
N["sollberger"] = {
    "human_rank": r(h.pct_rank), "human_n_quantified": int(h.n_quantified), "human_n_rep": int(h.n_rep),
    "human_n_protein_groups": int(h.n_detected),
    "mouse_n_quantified": int(m.n_quantified.sum()), "mouse_n_rep": int(m.n_rep.sum()),
    "mouse_in_report": bool(m.in_report.any()),
    "mouse_n_protein_groups_min": int(m.n_detected.min()), "mouse_n_protein_groups_max": int(m.n_detected.max()),
    "mouse_elane_rank_min": r(me.pct_rank.min(), 2),
}
hs = so[(so.species == "human") & (so.celltype == "blood neutrophils")].set_index("gene").pct_rank
N["sollberger"]["human_neutrophil_controls"] = {g: r(hs[g]) for g in ("MPO", "ELANE", "PRG2", "EPX", "CLC")}

# dataset sizes quoted on the page (populations per dataset; Rieckmann steady-state populations)
N["dataset_sizes"] = {ds: int(B[B.dataset == ds].celltype.nunique()) for ds in (HPA, MON, HH, HM, IMM, GNF, LIN)}

(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
