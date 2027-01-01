#!/usr/bin/env python3
"""Collect every displayed statistic for cd28-mouse-nk into numbers.json."""
import json
import pandas as pd

from common import HERE, RES

bulk = pd.read_csv(RES / "bulk_rna_cd28.tsv", sep="\t")
sc = pd.read_csv(RES / "scrna_celltype_cd28.tsv", sep="\t")
sc_don = pd.read_csv(RES / "scrna_donor_nk_vs_cd4.tsv", sep="\t")
hao_ct = pd.read_csv(RES / "hao_adt_cd28.tsv", sep="\t").set_index("celltype")
hao_don = pd.read_csv(RES / "hao_donor_fractions.tsv", sep="\t").set_index("donor")
tri = pd.read_csv(RES / "triana_fractions.tsv", sep="\t")
pax = pd.read_csv(RES / "paxdb_kim2014.tsv", sep="\t")
sizes = pd.read_csv(RES / "dataset_sizes.tsv", sep="\t").set_index("dataset")


def bval(ds, ct):
    return float(bulk[(bulk.dataset == ds) & (bulk.celltype == ct)]["value"].iloc[0])


def sc_row(ds, ct):
    return sc[(sc.dataset == ds) & (sc.celltype == ct)].iloc[0]


def tri_row(ds, grp):
    return tri[(tri.dataset == ds) & (tri.group == grp)].iloc[0]


def pax_row(ct, g):
    return pax[(pax.celltype == ct) & (pax.gene == g)].iloc[0]


# ImmGen ULI mouse populations
im_nk_dp = bval("ImmGen_ULI", "NK.27+11b+.Sp")
im_nk_mat = bval("ImmGen_ULI", "NK.27-11b+.Sp")
im_nk_mean = (im_nk_dp + im_nk_mat) / 2.0
im_nk_imm = bval("ImmGen_ULI", "NK.27+11b-.Sp")
im_nk_bm_imm = bval("ImmGen_ULI", "NK.27+11b-.BM")
im_nk_bm_dp = bval("ImmGen_ULI", "NK.27+11b+.BM")
im_nk_bm_mat = bval("ImmGen_ULI", "NK.27-11b+.BM")
im_cd4_sp = bval("ImmGen_ULI", "T.4.19-8-TCRb+CD4+.Sp")
im_cd4_nve = bval("ImmGen_ULI", "T.4.Nve.Sp")
im_cd8_nve = bval("ImmGen_ULI", "T.8.Nve.Sp")
im_pdc = bval("ImmGen_ULI", "DC.pDC.Sp")
im_b = bval("ImmGen_ULI", "B.Fo.Sp")
im_mono = bval("ImmGen_ULI", "Mo.6C+II-.Bl")

# Haemopedia mouse & human
hm_nk = bval("Haemopedia_mouse", "NK")
hm_cd4 = bval("Haemopedia_mouse", "CD4T")
hm_cd4_nve = bval("Haemopedia_mouse", "NveCD4T")
hm_pdc = bval("Haemopedia_mouse", "pDC")
hh_nk = bval("Haemopedia_human", "NK")
hh_cd4 = bval("Haemopedia_human", "CD4T")
hh_pdc = bval("Haemopedia_human", "pDC")

# HPA v26 human bulk
hpa_nk = bval("HPA_blood", "NK-cell")
hpa_cd4 = bval("HPA_blood", "naive CD4 T-cell")
mon_nk = bval("Monaco", "NK-cell")
mon_cd4 = bval("Monaco", "naive CD4 T-cell")
sch_nk = bval("Schmiedel", "NK-cell")
sch_cd4 = bval("Schmiedel", "naive CD4 T-cell")

# AIDA & OneK1K
aida_nk = sc_row("AIDA", "CD16+_NK")
aida_nk56 = sc_row("AIDA", "CD56+_NK")
aida_cd4 = sc_row("AIDA", "CD4+_T_naive")
aida_mono = sc_row("AIDA", "CD14+_Monocyte")
ok_nk = sc_row("OneK1K", "NK")
ok_cd4 = sc_row("OneK1K", "CD4 Naive")
ok_mono = sc_row("OneK1K", "CD14 Mono")
ok_b = sc_row("OneK1K", "B naive")

aida_pairs = sc_don[sc_don.dataset == "AIDA"]
ok_pairs = sc_don[sc_don.dataset == "OneK1K"]

# Hao 2021 CITE-seq
hao_all = hao_don.loc["all"]
hao_donors = hao_don.drop(index="all")
hao_b_naive_cen = float(hao_ct.loc["B naive", "cd28_centred"])
hao_b_naive_clr = float(hao_ct.loc["B naive", "cd28_clr"])
hao_b_naive_frac_cen = (hao_b_naive_cen - float(hao_all["cd28_centred_mono"])) / (
    float(hao_all["cd28_centred_cd4n"]) - float(hao_all["cd28_centred_mono"])
)
hao_b_naive_frac_clr = (hao_b_naive_clr - float(hao_all["cd28_clr_mono"])) / (
    float(hao_all["cd28_clr_cd4n"]) - float(hao_all["cd28_clr_mono"])
)

# Triana 2021 AbSeq
tri_h_all = tri_row("Healthy", "all")
tri_h_donors = tri[(tri.dataset == "Healthy") & (tri.group != "all")]
tri_200_all = tri_row("200AB_projected", "all")
tri_200_bm = tri_row("200AB_projected", "BM_200AB")
tri_200_pb = tri_row("200AB_projected", "PBMC_200AB")

# PaxDb Kim 2014
pax_cd4 = pax_row("CD4 T cells", "CD28")
pax_nk = pax_row("NK cells", "CD28")
pax_nk_ncam = pax_row("NK cells", "NCAM1")
pax_nk_prf1 = pax_row("NK cells", "PRF1")
pax_nk_gnly = pax_row("NK cells", "GNLY")
pax_b = pax_row("B cells", "CD28")
pax_mo = pax_row("Monocytes", "CD28")

N = {
    # Mouse bulk RNA
    "immgen_n_populations": int((bulk.dataset == "ImmGen_ULI").sum()),
    "immgen_nk_sp_mean_cpm": round(im_nk_mean, 2),
    "immgen_nk_27p11bp_sp_cpm": round(im_nk_dp, 2),
    "immgen_nk_27m11bp_sp_cpm": round(im_nk_mat, 2),
    "immgen_nk_27p11bm_sp_cpm": round(im_nk_imm, 2),
    "immgen_nk_bm_min_cpm": round(min(im_nk_bm_imm, im_nk_bm_dp, im_nk_bm_mat), 2),
    "immgen_nk_bm_max_cpm": round(max(im_nk_bm_imm, im_nk_bm_dp, im_nk_bm_mat), 2),
    "immgen_cd4_sp_cpm": round(im_cd4_sp, 2),
    "immgen_cd4_nve_sp_cpm": round(im_cd4_nve, 2),
    "immgen_cd8_nve_sp_cpm": round(im_cd8_nve, 2),
    "immgen_pdc_sp_cpm": round(im_pdc, 2),
    "immgen_b_fo_sp_cpm": round(im_b, 2),
    "immgen_mono_bl_cpm": round(im_mono, 2),
    "immgen_nk_to_cd4_ratio": round(im_nk_mean / im_cd4_sp, 4),
    "immgen_nk_to_cd4nve_ratio": round(im_nk_mean / im_cd4_nve, 4),

    "haem_mouse_nk_tpm": round(hm_nk, 2),
    "haem_mouse_cd4_tpm": round(hm_cd4, 2),
    "haem_mouse_cd4nve_tpm": round(hm_cd4_nve, 2),
    "haem_mouse_pdc_tpm": round(hm_pdc, 2),
    "haem_mouse_nk_to_cd4_ratio": round(hm_nk / hm_cd4, 4),

    # Human bulk RNA
    "hpa_human_nk_ntpm": round(hpa_nk, 2),
    "hpa_human_cd4nve_ntpm": round(hpa_cd4, 2),
    "hpa_human_nk_to_cd4_ratio": round(hpa_nk / hpa_cd4, 5),
    "monaco_human_nk_ntpm": round(mon_nk, 2),
    "monaco_human_cd4nve_ntpm": round(mon_cd4, 2),
    "monaco_human_nk_to_cd4_ratio": round(mon_nk / mon_cd4, 5),
    "schmiedel_human_nk_tpm": round(sch_nk, 2),
    "schmiedel_human_cd4nve_tpm": round(sch_cd4, 2),
    "schmiedel_human_nk_to_cd4_ratio": round(sch_nk / sch_cd4, 5),
    "haem_human_nk_rpkm": round(hh_nk, 3),
    "haem_human_cd4_rpkm": round(hh_cd4, 2),
    "haem_human_pdc_rpkm": round(hh_pdc, 3),
    "haem_human_nk_to_cd4_ratio": round(hh_nk / hh_cd4, 5),
    "bulk_ratio_fold_min": round((im_nk_mean / im_cd4_sp) / (mon_nk / mon_cd4), 1),
    "bulk_ratio_fold_max": round((hm_nk / hm_cd4) / (hh_nk / hh_cd4), 1),

    # Human single-cell RNA (AIDA & OneK1K)
    "aida_n_cells_total": int(sizes.at["AIDA", "n_cells"]),
    "aida_n_donors_total": int(sizes.at["AIDA", "n_donors"]),
    "aida_pdc_cpm": round(float(sc_row("AIDA", "pDC")["cd28_mean_donor_cpm"]), 2),
    "aida_nk_n_cells": int(aida_nk["n_cells"]),
    "aida_cd4n_n_cells": int(aida_cd4["n_cells"]),
    "aida_nk_n_donors": int(aida_nk["n_donors"]),
    "aida_paired_donors": int(len(aida_pairs)),
    "aida_paired_donors_lt_0p15": int((aida_pairs["ratio"] < 0.15).sum()),
    "aida_paired_frac_lt_0p15": round(float((aida_pairs["ratio"] < 0.15).mean()), 4),
    "aida_nk_cpm": round(float(aida_nk["cd28_mean_donor_cpm"]), 3),
    "aida_nk56_cpm": round(float(aida_nk56["cd28_mean_donor_cpm"]), 3),
    "aida_cd4n_cpm": round(float(aida_cd4["cd28_mean_donor_cpm"]), 2),
    "aida_mono_cpm": round(float(aida_mono["cd28_mean_donor_cpm"]), 3),
    "aida_nk_to_cd4n_ratio": round(float(aida_nk["cd28_mean_donor_cpm"] / aida_cd4["cd28_mean_donor_cpm"]), 4),
    "aida_donor_median_ratio": round(float(aida_pairs["ratio"].median()), 4),

    "onek1k_n_cells_total": int(sizes.at["OneK1K", "n_cells"]),
    "onek1k_n_donors_total": int(sizes.at["OneK1K", "n_donors"]),
    "onek1k_pdc_cpm": round(float(sc_row("OneK1K", "pDC")["cd28_mean_donor_cpm"]), 2),
    "onek1k_nk_n_cells": int(ok_nk["n_cells"]),
    "onek1k_cd4n_n_cells": int(ok_cd4["n_cells"]),
    "onek1k_nk_n_donors": int(ok_nk["n_donors"]),
    "onek1k_paired_donors": int(len(ok_pairs)),
    "onek1k_nk_cpm": round(float(ok_nk["cd28_mean_donor_cpm"]), 3),
    "onek1k_cd4n_cpm": round(float(ok_cd4["cd28_mean_donor_cpm"]), 2),
    "onek1k_mono_cpm": round(float(ok_mono["cd28_mean_donor_cpm"]), 3),
    "onek1k_bnaive_cpm": round(float(ok_b["cd28_mean_donor_cpm"]), 3),
    "onek1k_nk_to_cd4n_ratio": round(float(ok_nk["cd28_mean_donor_cpm"] / ok_cd4["cd28_mean_donor_cpm"]), 4),
    "onek1k_donor_median_ratio": round(float(ok_pairs["ratio"].median()), 4),

    # Hao 2021 CITE-seq
    "hao_n_cells_total": int(hao_ct["n_cells"].sum()),
    "hao_n_antibodies": int(sizes.at["Hao_3P_ADT", "n_antibodies"]),
    "hao_pdc_centred": round(float(hao_ct.loc["pDC", "cd28_centred"]), 3),
    "hao_n_donors": int(len(hao_donors)),
    "hao_n_nk": int(hao_all["n_nk"]),
    "hao_n_cd4n": int(hao_all["n_cd4_naive"]),
    "hao_n_mono": int(hao_all["n_cd14_mono"]),
    "hao_nk_centred": round(float(hao_all["cd28_centred_nk"]), 4),
    "hao_mono_centred": round(float(hao_all["cd28_centred_mono"]), 4),
    "hao_cd4n_centred": round(float(hao_all["cd28_centred_cd4n"]), 4),
    "hao_nk_frac_centred": round(float(hao_all["cd28_centred_frac"]), 4),
    "hao_nk_frac_clr": round(float(hao_all["cd28_clr_frac"]), 4),
    "hao_nk_raw_mean": round(float(hao_all["cd28_raw_nk"]), 2),
    "hao_mono_raw_mean": round(float(hao_all["cd28_raw_mono"]), 2),
    "hao_cd4n_raw_mean": round(float(hao_all["cd28_raw_cd4n"]), 2),
    "hao_bnaive_centred": round(hao_b_naive_cen, 4),
    "hao_bnaive_frac_centred": round(hao_b_naive_frac_cen, 4),
    "hao_bnaive_frac_clr": round(hao_b_naive_frac_clr, 4),
    "hao_donor_frac_centred_min": round(float(hao_donors["cd28_centred_frac"].min()), 4),
    "hao_donor_frac_centred_max": round(float(hao_donors["cd28_centred_frac"].max()), 4),
    "hao_donor_frac_clr_min": round(float(hao_donors["cd28_clr_frac"].min()), 4),
    "hao_donor_frac_clr_max": round(float(hao_donors["cd28_clr_frac"].max()), 4),

    # Triana 2021 AbSeq
    "triana_healthy_n_donors": int(len(tri_h_donors)),
    "triana_healthy_n_antibodies": int(sizes.at["Triana_Healthy", "n_antibodies"]),
    "triana_200ab_n_antibodies": int(sizes.at["Triana_200AB_projected", "n_antibodies"]),
    "triana_healthy_n_nk": int(tri_h_all["n_nk"]),
    "triana_healthy_n_cd4n": int(tri_h_all["n_cd4n"]),
    "triana_healthy_frac_centred": round(float(tri_h_all["cd28_centred_frac"]), 4),
    "triana_healthy_frac_clr": round(float(tri_h_all["cd28_clr_frac"]), 4),
    "triana_healthy_donor_min_centred": round(float(tri_h_donors["cd28_centred_frac"].min()), 4),
    "triana_healthy_donor_max_centred": round(float(tri_h_donors["cd28_centred_frac"].max()), 4),
    "triana_healthy_nk_rna_det": round(float(tri_h_all["nk_rna_det"]), 4),
    "triana_healthy_cd4n_rna_det": round(float(tri_h_all["cd4n_rna_det"]), 4),
    "triana_200ab_n_nk": int(tri_200_all["n_nk"]),
    "triana_200ab_n_cd4n": int(tri_200_all["n_cd4n"]),
    "triana_200ab_frac_centred": round(float(tri_200_all["cd28_centred_frac"]), 4),
    "triana_200ab_frac_clr": round(float(tri_200_all["cd28_clr_frac"]), 4),
    "triana_200ab_bm_frac_centred": round(float(tri_200_bm["cd28_centred_frac"]), 4),
    "triana_200ab_pbmc_frac_centred": round(float(tri_200_pb["cd28_centred_frac"]), 4),
    "triana_200ab_bm_frac_clr": round(float(tri_200_bm["cd28_clr_frac"]), 4),
    "triana_200ab_pbmc_frac_clr": round(float(tri_200_pb["cd28_clr_frac"]), 4),
    # one donor, two tissues: summarize by the mean of the per-tissue fractions, because pooling cells across tissues
    # whose NK and naive CD4 T shares differ gives a value below both tissues
    "triana_200ab_tissue_mean_frac_centred": round((float(tri_200_bm["cd28_centred_frac"])
                                                    + float(tri_200_pb["cd28_centred_frac"])) / 2, 4),
    "triana_200ab_tissue_mean_frac_clr": round((float(tri_200_bm["cd28_clr_frac"])
                                                + float(tri_200_pb["cd28_clr_frac"])) / 2, 4),

    # PaxDb Kim 2014 mass spectrometry
    "paxdb_cd4_cd28_ppm": round(float(pax_cd4["ppm"]), 1),
    "paxdb_cd4_cd28_spectra": int(pax_cd4["spectral_count"]),
    "paxdb_cd4_cd28_rank": round(float(pax_cd4["rank_pct"]), 3),
    "paxdb_cd4_n_proteins": int(pax_cd4["n_proteins"]),
    "paxdb_nk_cd28_ppm": round(float(pax_nk["ppm"]), 1),
    "paxdb_nk_n_proteins": int(pax_nk["n_proteins"]),
    "paxdb_nk_ncam1_ppm": round(float(pax_nk_ncam["ppm"]), 1),
    "paxdb_nk_prf1_ppm": round(float(pax_nk_prf1["ppm"]), 1),
    "paxdb_nk_gnly_ppm": round(float(pax_nk_gnly["ppm"]), 1),
    "paxdb_b_n_proteins": int(pax_b["n_proteins"]),
    "paxdb_mono_n_proteins": int(pax_mo["n_proteins"]),
}

out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=2, sort_keys=True) + "\n")
print(f"wrote {len(N)} values to {out}")
