"""Collect every number shown on the page into numbers.json, from the tables in results/."""
import json

import numpy as np
import pandas as pd

from common import AN, RES, orthologs

B = pd.read_csv(RES / "bulk_long.tsv", sep="\t")
H = pd.read_csv(RES / "hao_celltype.tsv", sep="\t")
C = pd.read_csv(RES / "cellxgene_long.tsv", sep="\t")
HD = pd.read_csv(RES / "hao_donor.tsv", sep="\t")
ALL = pd.concat([B, H, C], ignore_index=True)


def r(x, d=3):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


def get(ds, ct, g):
    row = ALL[(ALL.dataset == ds) & (ALL.celltype == ct) & (ALL.gene == g)]
    assert len(row) == 1, (ds, ct, g, len(row))
    return row.iloc[0]


# pDC populations and same-dataset reference populations (positive controls)
MOUSE_PDC = {
    "ImmGen ULI RNA-seq": ["DC.pDC.Sp"],
    "ImmGen MNP RNA-seq": sorted(B[(B.dataset == "ImmGen MNP RNA-seq") & B.celltype.str.startswith("DC.pDC")].celltype.unique()),
    "ImmGen microarray": sorted(B[(B.dataset == "ImmGen microarray") & B.celltype.str.startswith("DC.pDC")].celltype.unique()),
    "Haemopedia mouse RNA-seq": ["pDC"],
}
MOUSE_REF = {"ImmGen ULI RNA-seq": "NK.27-11b+.Sp", "ImmGen MNP RNA-seq": "DC.mig.11bp.LuLN", "ImmGen microarray": "NK.Sp",
             "Haemopedia mouse RNA-seq": "NK"}
HUMAN_PDC = {"HPA blood atlas": "plasmacytoid DC", "Monaco sorted RNA-seq": "plasmacytoid DC", "Haemopedia human RNA-seq": "pDC",
             "Hao PBMC 3' scRNA-seq": "pDC", "AIDA scRNA-seq": "pDC", "OneK1K scRNA-seq": "pDC"}
HUMAN_REF = {"HPA blood atlas": "NK-cell", "Monaco sorted RNA-seq": "NK-cell", "Haemopedia human RNA-seq": "NK",
             "Hao PBMC 3' scRNA-seq": "NK"}
KEY = {"ImmGen ULI RNA-seq": "immgen_uli", "ImmGen MNP RNA-seq": "immgen_mnp", "ImmGen microarray": "immgen_array",
       "Haemopedia mouse RNA-seq": "haemopedia_mouse", "HPA blood atlas": "hpa", "Monaco sorted RNA-seq": "monaco",
       "Haemopedia human RNA-seq": "haemopedia_human", "Hao PBMC 3' scRNA-seq": "hao", "AIDA scRNA-seq": "aida",
       "OneK1K scRNA-seq": "onek1k"}

N = {"universe_genes": int(len(orthologs())), "mouse": {}, "human": {}}
mouse_pdc_ranks, mouse_pdc_vals = [], {}
for ds, pops in MOUSE_PDC.items():
    k = KEY[ds]
    d = {"pdc": {}, "n_pdc_populations": len(pops)}
    for p in pops:
        a, b = get(ds, p, "Il18r1"), get(ds, p, "Il18rap")
        d["pdc"][p] = {"il18r1": r(a.value, 2), "il18r1_rank": r(a.pct_rank), "il18rap": r(b.value, 2), "il18rap_rank": r(b.pct_rank),
                       "bst2_rank": r(get(ds, p, "Bst2").pct_rank)}
        mouse_pdc_ranks.append(a.pct_rank)
    ref = MOUSE_REF[ds]
    a, b = get(ds, ref, "Il18r1"), get(ds, ref, "Il18rap")
    d["reference"] = {"population": ref, "il18r1": r(a.value, 1), "il18r1_rank": r(a.pct_rank), "il18rap": r(b.value, 1),
                      "il18rap_rank": r(b.pct_rank)}
    vals = [d["pdc"][p]["il18r1"] for p in pops]
    rks = [d["pdc"][p]["il18r1_rank"] for p in pops]
    d["il18r1_min"], d["il18r1_max"] = min(vals), max(vals)
    d["il18r1_rank_min"], d["il18r1_rank_max"] = min(rks), max(rks)
    d["n_universe"] = int(get(ds, pops[0], "Il18r1").n_universe)
    N["mouse"][k] = d
# ImmGen ULI: every NK population, and the pDC-to-NK fold difference
nk = B[(B.dataset == "ImmGen ULI RNA-seq") & (B.gene == "Il18r1") & B.celltype.str.match(r"^NK\.")]
N["mouse"]["immgen_uli"]["nk_il18r1_min"] = r(nk.value.min(), 0)
N["mouse"]["immgen_uli"]["nk_il18r1_max"] = r(nk.value.max(), 0)
N["mouse"]["immgen_uli"]["nk_rank_min"] = r(nk.pct_rank.min(), 2)
N["mouse"]["immgen_uli"]["nk_over_pdc_fold"] = r(nk.value.min() / get("ImmGen ULI RNA-seq", "DC.pDC.Sp", "Il18r1").value, 0)
nka = B[(B.dataset == "ImmGen microarray") & (B.gene == "Il18r1") & B.celltype.str.match(r"^NK\.")]
N["mouse"]["immgen_array"]["nk_rank_min"] = r(nka.pct_rank.min(), 3)
N["mouse"]["immgen_array"]["n_nk_populations"] = int(len(nka))
N["mouse"]["n_pdc_populations"] = int(len(mouse_pdc_ranks))
N["mouse"]["pdc_il18r1_rank_max"] = r(max(mouse_pdc_ranks))
N["mouse"]["pdc_il18r1_rank_min"] = r(min(mouse_pdc_ranks))
N["mouse"]["n_pdc_rank_below_half"] = int(sum(x < 0.5 for x in mouse_pdc_ranks))
mig = B[(B.dataset == "ImmGen MNP RNA-seq") & (B.gene == "Il18r1") & (B.celltype == "DC.mig.11bp.LuLN")].iloc[0]
N["mouse"]["immgen_mnp"]["migratory_cdc2_il18r1"] = r(mig.value, 0)
hm_cdc2 = get("Haemopedia mouse RNA-seq", "cDC2", "Il18r1")
N["mouse"]["haemopedia_mouse"]["cdc2_il18r1"] = r(hm_cdc2.value, 2)
N["mouse"]["haemopedia_mouse"]["cdc2_il18r1_rank"] = r(hm_cdc2.pct_rank)

human_ranks = []
for ds, ct in HUMAN_PDC.items():
    k = KEY[ds]
    a, b = get(ds, ct, "IL18R1"), get(ds, ct, "IL18RAP")
    d = {"pdc_il18r1": r(a.value, 2 if a.value < 20 else 1), "pdc_il18r1_rank": r(a.pct_rank), "pdc_il18rap": r(b.value, 2),
         "pdc_il18rap_rank": r(b.pct_rank), "n_universe": int(a.n_universe), "unit": a.unit}
    human_ranks.append(a.pct_rank)
    if ds in HUMAN_REF:
        c, e = get(ds, HUMAN_REF[ds], "IL18R1"), get(ds, HUMAN_REF[ds], "IL18RAP")
        d["nk_il18r1"], d["nk_il18r1_rank"] = r(c.value, 1), r(c.pct_rank)
        d["nk_il18rap"], d["nk_il18rap_rank"] = r(e.value, 1), r(e.pct_rank)
    if "n_cells" in a and not pd.isna(a.n_cells):
        d["pdc_n_cells"] = int(a.n_cells)
    if "frac_detected" in a and not pd.isna(a.frac_detected):
        d["pdc_il18r1_detected"] = r(a.frac_detected)
        d["pdc_il18r1_detected_pct"] = r(100 * a.frac_detected, 1)
    if "n_donor_groups" in a and not pd.isna(a.n_donor_groups):
        d["pdc_donor_groups"] = int(a.n_donor_groups)
        d["pdc_n_cells_kept"] = int(a.n_cells_kept)   # pDCs in the donor groups behind the mean CPM and the rank
        d["pdc_pooled_cpm"] = r(a.pooled_cpm, 1)
    N["human"][k] = d
N["human"]["pdc_il18r1_rank_min"] = r(min(human_ranks))
N["human"]["pdc_il18r1_rank_max"] = r(max(human_ranks))
N["human"]["n_datasets"] = len(human_ranks)
# second-ranked human cells and cDC2
N["human"]["aida"]["cdc2_il18r1"] = r(get("AIDA scRNA-seq", "cDC2", "IL18R1").value, 1)
N["human"]["aida"]["cdc2_il18r1_rank"] = r(get("AIDA scRNA-seq", "cDC2", "IL18R1").pct_rank)
N["human"]["hao"]["cdc2_il18r1"] = r(get("Hao PBMC 3' scRNA-seq", "cDC2", "IL18R1").value, 1)
N["human"]["hao"]["nk_cd56bright_il18r1"] = r(get("Hao PBMC 3' scRNA-seq", "NK_CD56bright", "IL18R1").value, 0)
N["human"]["hao"]["nk_cd56bright_il18rap"] = r(get("Hao PBMC 3' scRNA-seq", "NK_CD56bright", "IL18RAP").value, 0)
N["human"]["hao"]["pdc_lilra4_detected_pct"] = r(100 * get("Hao PBMC 3' scRNA-seq", "pDC", "LILRA4").frac_detected, 1)
dd = HD[(HD.gene == "IL18R1") & (HD.celltype == "pDC")]
N["human"]["hao"]["n_donors"] = int(dd.donor.nunique())
N["human"]["hao"]["pdc_donor_cpm_min"] = r(dd.cpm.min(), 1)
N["human"]["hao"]["pdc_donor_cpm_max"] = r(dd.cpm.max(), 1)
N["human"]["hao"]["pdc_donor_ncells_min"] = int(dd.n_cells.min())

# Haemopedia, same laboratory and pipeline in both species
PAIRS = [("NK", "NK"), ("pDC", "pDC"), ("myDC", "cDC2"), ("Mono", "MonoPB"), ("Neut", "NeutPB"), ("Eo", "Eo"),
         ("NveB", "Fob"), ("CD4T", "CD4T"), ("CD8T", "CD8T")]
hp = {}
for h_ct, m_ct in PAIRS:
    hp[h_ct] = {"human_rank": r(get("Haemopedia human RNA-seq", h_ct, "IL18R1").pct_rank),
                "mouse_rank": r(get("Haemopedia mouse RNA-seq", m_ct, "Il18r1").pct_rank), "mouse_population": m_ct}
N["haemopedia_pairs"] = hp
# rank gaps from the unrounded percentile ranks
gap = {h_ct: get("Haemopedia human RNA-seq", h_ct, "IL18R1").pct_rank
       - get("Haemopedia mouse RNA-seq", m_ct, "Il18r1").pct_rank for h_ct, m_ct in PAIRS}
N["haemopedia_pdc_rank_gap"] = r(gap["pDC"], 2)
others = [abs(v) for k, v in gap.items() if k != "pDC"]
N["haemopedia_max_gap_other_cells"] = r(max(others), 2)
# dataset sizes (cell populations or cells)
N["dataset_sizes"] = {KEY[ds]: int(B[B.dataset == ds].celltype.nunique()) for ds in B.dataset.unique()}
h1 = H[H.gene == "IL18R1"]
N["dataset_sizes"]["hao_cells"] = int(h1.n_cells.sum())
N["dataset_sizes"]["hao_celltypes"] = int(h1.celltype.nunique())
# IL18RAP (beta chain) ranges in pDCs and NK cells
mr = [v["il18rap_rank"] for d in N["mouse"].values() if isinstance(d, dict) and "pdc" in d for v in d["pdc"].values()]
mv = [v["il18rap"] for d in N["mouse"].values() if isinstance(d, dict) and "pdc" in d for v in d["pdc"].values()]
N["mouse"]["pdc_il18rap_rank_min"], N["mouse"]["pdc_il18rap_rank_max"] = min(mr), max(mr)
N["mouse"]["immgen_mnp"]["il18rap_max"] = max(v["il18rap"] for v in N["mouse"]["immgen_mnp"]["pdc"].values())
N["mouse"]["immgen_mnp"]["il18rap_min"] = min(v["il18rap"] for v in N["mouse"]["immgen_mnp"]["pdc"].values())
hk = [k for k in KEY.values() if k in N["human"]]
N["human"]["pdc_il18rap_rank_min"] = min(N["human"][k]["pdc_il18rap_rank"] for k in hk)
N["human"]["pdc_il18rap_rank_max"] = max(N["human"][k]["pdc_il18rap_rank"] for k in hk)
N["human"]["pdc_il18rap_min"] = min(N["human"][k]["pdc_il18rap"] for k in hk)
N["human"]["pdc_il18rap_max"] = max(N["human"][k]["pdc_il18rap"] for k in hk)
N["human"]["nk_il18rap_min"] = min(N["human"][k]["nk_il18rap"] for k in hk if "nk_il18rap" in N["human"][k])
N["human"]["nk_il18rap_max"] = max(N["human"][k]["nk_il18rap"] for k in hk if "nk_il18rap" in N["human"][k])
N["human"]["nk_il18r1_rank_min"] = min(N["human"][k]["nk_il18r1_rank"] for k in hk if "nk_il18r1_rank" in N["human"][k])
N["human"]["nk_il18r1_rank_max"] = max(N["human"][k]["nk_il18r1_rank"] for k in hk if "nk_il18r1_rank" in N["human"][k])
N["human"]["n_donors_cohorts"] = {KEY[ds]: int(C[C.dataset == ds].n_donors.iloc[0]) for ds in ["AIDA scRNA-seq", "OneK1K scRNA-seq"]}
# the four phagocyte-dataset subsets sorted as double-negative or SiglecH-negative carry less Siglech and may be less pure;
# IL18RAP and Bst2 in the other nine pDC populations, Bst2 in every non-pDC mouse population, and NK transcripts in the DN subsets
LESS_PURE = ["DC.pDC.DN.BM", "DC.pDC.DN.Sp", "DC.pDC.SigHn6Cp.BM", "DC.pDC.SigHn6Cp.Sp"]
assert all(p in MOUSE_PDC["ImmGen MNP RNA-seq"] for p in LESS_PURE)
main = [(ds, p) for ds, pops in MOUSE_PDC.items() for p in pops if p not in LESS_PURE]
N["mouse"]["n_pdc_main"] = len(main)
N["mouse"]["pdc_main_il18rap_rank_min"] = r(min(get(ds, p, "Il18rap").pct_rank for ds, p in main))
N["mouse"]["pdc_main_il18rap_rank_max"] = r(max(get(ds, p, "Il18rap").pct_rank for ds, p in main))
main_bst2 = min(get(ds, p, "Bst2").pct_rank for ds, p in main)
lp_bst2 = [get("ImmGen MNP RNA-seq", p, "Bst2").pct_rank for p in LESS_PURE]
pdc_keys = {(ds, p) for ds, pops in MOUSE_PDC.items() for p in pops}
ob = B[(B.species == "mouse") & (B.gene == "Bst2")]
ob = ob[[(ds, ct) not in pdc_keys for ds, ct in zip(ob.dataset, ob.celltype)]]
N["mouse"]["pdc_main_bst2_rank_min"] = r(main_bst2)
N["mouse"]["pdc_less_pure_bst2_rank_min"], N["mouse"]["pdc_less_pure_bst2_rank_max"] = r(min(lp_bst2)), r(max(lp_bst2))
N["mouse"]["n_other_populations_bst2"] = int(len(ob))
N["mouse"]["other_bst2_rank_max"] = r(ob.pct_rank.max())
assert main_bst2 > ob.pct_rank.max()
for p, k in [("DC.pDC.DN.BM", "dn_bm"), ("DC.pDC.DN.Sp", "dn_sp")]:
    N["mouse"]["immgen_mnp"][f"{k}_nkg7_rank"] = r(get("ImmGen MNP RNA-seq", p, "Nkg7").pct_rank)
gaps = sorted(((abs(v), k) for k, v in gap.items() if k != "pDC"), reverse=True)
N["haemopedia_second_gap_other_cells"] = r(gaps[1][0], 2)
(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
