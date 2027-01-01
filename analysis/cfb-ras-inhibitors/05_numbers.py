#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json and add the derived values quoted on the page."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
T = json.load(open(RES / "numbers_tahoe.json"))
G = json.load(open(RES / "numbers_geo.json"))
M = json.load(open(RES / "numbers_mixseq.json"))
W = pd.read_csv(RES / "tahoe_wells.tsv", sep="\t").set_index("sample")
core = W[W["mapk_class"].isin(["MEK", "pan-RAS(ON)", "SOS1"])].copy()
core["drug0"] = core["drug"].str.replace(" (DMSO_TF solvate)", "", regex=False)
core_top = core[core["dose_uM"] == 5].groupby("drug0")["CFB_median"].max()
G110 = ["PU8988T", "PANC1", "MiaPaca2", "A549", "H2030", "H460"]

derived = {
    # log2 fold changes shown as fold changes
    "fold_p8_trametinib": 2 ** T["p8_trametinib_cfb_median"],
    "fold_p8_trametinib_ci_lo": 2 ** T["p8_trametinib_cfb_ci_lo"],
    "fold_p8_trametinib_ci_hi": 2 ** T["p8_trametinib_cfb_ci_hi"],
    "fold_p8_cobimetinib": 2 ** T["p8_cobimetinib_cfb_median"],
    "fold_p8_kras_mut": 2 ** T["p8_trametinib_kras_mut_median"],
    "fold_p8_kras_other": 2 ** T["p8_trametinib_kras_other_median"],
    "fold_p8_pancreas_min": 2 ** T["p8_pancreas_min"],
    "fold_p8_pancreas_max": 2 ** T["p8_pancreas_max"],
    "fold_p8_hpne_trametinib": 2 ** T["p8_hpne_trametinib"],
    # raw FPKM ratios in GSE110397 (no pseudocount)
    "ratio_gse110397_PU8988T_tram": G["gse110397_PU8988T_tram"] / G["gse110397_PU8988T_veh"],
    "ratio_gse110397_PANC1_tram": G["gse110397_PANC1_tram"] / G["gse110397_PANC1_veh"],
    "ratio_gse110397_MiaPaca2_tram": G["gse110397_MiaPaca2_tram"] / G["gse110397_MiaPaca2_veh"],
    "ratio_gse110397_A549_tram": G["gse110397_A549_tram"] / G["gse110397_A549_veh"],
    "ratio_gse110397_PU8988T_palbo": G["gse110397_PU8988T_palbo"] / G["gse110397_PU8988T_veh"],
    "fold_gse110397_median_tram": 2 ** G["gse110397_median_lfc_tram"],
    "fold_gse303051_median": 2 ** G["gse303051_median_lfc"],
    "ratio_gse201412_AsPC1_24h": G["gse201412_AsPC1_cpm_24h"] / G["gse201412_AsPC1_cpm_dmso"],
    # bulk RNA studies pooled: comparisons with a CFB rise above 0.2 log2 units
    "geo_n_up02_all": sum(G[f"gse110397_{k}_lfc_tram"] > 0.2 for k in G110) + G["gse201412_n_up_24h"] + G["gse303051_n_up"],
    "geo_n_comparisons_all": len(G110) + G["gse201412_n_lines"] + G["gse303051_n_lines"],
    # MEK, pan-RAS(ON) and SOS1 inhibitors (trametinib and its solvate counted once): how many reach 0.5 at 5 uM
    "core_n_drugs": int(core["drug0"].nunique()),
    "core_n_drugs_top_dose_ge05": int((core_top >= 0.5).sum()),
    # interferon readout in the plate-8 trametinib well
    "p8_trametinib_stat1_median": float(W.loc["smp_2192", "STAT1_median"]),
    # MIX-Seq
    "mixseq_expt3_pooled_ratio_tram_dmso": M["mixseq_expt3_tram_cfb_per10k"] / M["mixseq_expt3_dmso_cfb_per10k"],
    "mixseq_expt3_pct_lines_no_reads": 100 * M["mixseq_tram_expt3_share_lines_no_CFB_reads"],
    "tahoe_cells_million": T["tahoe_cells"] / 1e6,
    # Tahoe scan
    "scan_pct_up1_other": 100 * T["scan_n_up1_other"] / T["scan_n_up1"],
}
out = {"tahoe": T, "geo": G, "mixseq": M, "derived": derived}
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(derived, indent=1))
