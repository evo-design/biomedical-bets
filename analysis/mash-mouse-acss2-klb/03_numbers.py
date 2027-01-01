"""Build analysis/mash-mouse-acss2-klb/numbers.json from results/ tables."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def main():
    ds = pd.read_csv(RES / "datasets.tsv", sep="\t")
    meta = pd.read_csv(RES / "focal_meta.tsv", sep="\t").set_index("gene_h")
    hf = pd.read_csv(RES / "human_focal.tsv", sep="\t")
    mf = pd.read_csv(RES / "mouse_focal.tsv", sep="\t")
    bg = pd.read_csv(RES / "background_summary.tsv", sep="\t").iloc[0]
    sc = pd.read_csv(RES / "cholesterol_scores.tsv", sep="\t").set_index("dataset")
    corr = pd.read_csv(RES / "srebp2_correlations.tsv", sep="\t").set_index("gene")
    arms = pd.read_csv(RES / "gse99010_arms.tsv", sep="\t").set_index("contrast")

    def hval(cohort, gene, col):
        return float(hf[(hf["cohort"] == cohort) & (hf["gene"] == gene)][col].iloc[0])

    def mval(model, gene, col):
        return float(mf[(mf["model"] == model) & (mf["gene"] == gene)][col].iloc[0])

    h_disc = ds[(ds["species"] == "human") & (ds["group"] == "discovery")]
    h_indep = ds[(ds["species"] == "human") & (ds["group"] == "independent")]
    m_mash = ds[(ds["species"] == "mouse") & (ds["group"].isin(["mash_discovery", "mash_extra"]))]

    chol_sc = sc[sc["category"] == "cholesterol_mash"]["srebp2_score"]
    h_sqle = hf[(hf["group"] == "discovery") & (hf["gene"] == "SQLE")]["lfc"]

    # Counts across all 8 human cohorts
    h8_acly_pos = int((hf[hf["gene"] == "ACLY"]["lfc"] > 0).sum())
    h8_acly_sig = int((hf[hf["gene"] == "ACLY"]["z"] > 1.96).sum())
    h8_acss2_sig = int((hf[hf["gene"] == "ACSS2"]["z"] > 1.96).sum())
    h8_klb_sig_neg = int((hf[hf["gene"] == "KLB"]["z"] < -1.96).sum())

    # Composition-adjusted mouse Z scores (act and quies marker sets), counted across the 10 mouse MASH datasets and
    # summarized over the datasets with at least ADJ_MIN_N mice per group, where the adjusted model keeps residual
    # degrees of freedom (the 3-vs-3, 2-vs-2, and 5-vs-5 sets leave too few to fit 6-7 parameters).
    ADJ_MIN_N = 8
    mm = mf[mf["group"].isin(["mash_discovery", "mash_extra"])].copy()
    mm["min_n"] = mm[["n_case", "n_ctrl"]].min(axis=1)

    def adj_summary(gene):
        g = mm[mm["gene"] == gene]
        big = g[g["min_n"] >= ADJ_MIN_N]
        sig = lambda d, c: d[c] < -1.96  # noqa: E731
        stouffer = lambda d, c: float(d[c].sum() / np.sqrt(len(d)))  # noqa: E731
        return {
            "n10_sig_neg": int(sig(g, "z").sum()),
            "n10_sig_neg_adj_act": int(sig(g, "z_adj_act").sum()),
            "n10_sig_neg_adj_quies": int(sig(g, "z_adj_quies").sum()),
            "n10_sig_neg_adj_both": int((sig(g, "z_adj_act") & sig(g, "z_adj_quies")).sum()),
            "nbig": int(len(big)),
            "nbig_sig_neg": int(sig(big, "z").sum()),
            "nbig_sig_neg_adj_both": int((sig(big, "z_adj_act") & sig(big, "z_adj_quies")).sum()),
            "nbig_sig_neg_adj_any": int((sig(big, "z_adj_act") | sig(big, "z_adj_quies")).sum()),
            "big_z": round(stouffer(big, "z"), 2),
            "big_z_adj_act": round(stouffer(big, "z_adj_act"), 2),
            "big_z_adj_quies": round(stouffer(big, "z_adj_quies"), 2),
        }

    adj_klb = adj_summary("Klb")
    adj_acss2 = adj_summary("Acss2")
    if adj_klb["nbig"] != adj_acss2["nbig"]:
        raise RuntimeError("adjusted-dataset sets differ between Klb and Acss2")

    nums = {
        # Sample & dataset counts
        "n_human_disc_cohorts": int(len(h_disc)),
        "n_human_indep_cohorts": int(len(h_indep)),
        "n_human_total_cohorts": int(len(h_disc) + len(h_indep)),
        "n_human_disc_samples": int((h_disc["n_case"] + h_disc["n_ctrl"]).sum()),
        "n_human_indep_samples": int((h_indep["n_case"] + h_indep["n_ctrl"]).sum()),
        "n_human_total_samples": int((h_disc["n_case"] + h_disc["n_ctrl"]).sum() + (h_indep["n_case"] + h_indep["n_ctrl"]).sum()),
        "n_mouse_disc_models": int((m_mash["group"] == "mash_discovery").sum()),
        "n_mouse_extra_models": int((m_mash["group"] == "mash_extra").sum()),
        "n_mouse_mash_total": int(len(m_mash)),
        "n_mouse_chol_models": int(len(chol_sc)),
        "n_mouse_mash_samples": int((m_mash["n_case"] + m_mash["n_ctrl"]).sum()),

        # Human 6-cohort discovery meta-analysis
        "h6_acly_z": round(float(meta.loc["ACLY", "h6_stouffer_z"]), 2),
        "h6_acly_z_adj_act": round(float(meta.loc["ACLY", "h6_z_adj_act"]), 2),
        "h6_acly_z_adj_quies": round(float(meta.loc["ACLY", "h6_z_adj_quies"]), 2),
        "h6_acly_mean_lfc": round(float(meta.loc["ACLY", "h6_mean_lfc"]), 2),
        "h6_acly_n_pos": int(meta.loc["ACLY", "h6_n_pos"]),
        "h6_acly_n_sig": int(meta.loc["ACLY", "h6_n_sig_pos"]),

        "h6_acss2_z": round(float(meta.loc["ACSS2", "h6_stouffer_z"]), 2),
        "h6_acss2_z_adj_act": round(float(meta.loc["ACSS2", "h6_z_adj_act"]), 2),
        "h6_acss2_z_adj_quies": round(float(meta.loc["ACSS2", "h6_z_adj_quies"]), 2),
        "h6_acss2_mean_lfc": round(float(meta.loc["ACSS2", "h6_mean_lfc"]), 2),
        "h6_acss2_n_pos": int(meta.loc["ACSS2", "h6_n_pos"]),
        "h6_acss2_n_sig": int(meta.loc["ACSS2", "h6_n_sig_pos"]),

        "h6_klb_z": round(float(meta.loc["KLB", "h6_stouffer_z"]), 2),
        "h6_klb_z_adj_act": round(float(meta.loc["KLB", "h6_z_adj_act"]), 2),
        "h6_klb_z_adj_quies": round(float(meta.loc["KLB", "h6_z_adj_quies"]), 2),
        "h6_klb_mean_lfc": round(float(meta.loc["KLB", "h6_mean_lfc"]), 2),
        "h6_klb_n_pos": int(meta.loc["KLB", "h6_n_pos"]),
        "h6_klb_n_sig": int(meta.loc["KLB", "h6_n_sig_pos"]),

        "h6_me1_z": round(float(meta.loc["ME1", "h6_stouffer_z"]), 2),
        "h6_me1_z_adj_act": round(float(meta.loc["ME1", "h6_z_adj_act"]), 2),
        "h6_me1_z_adj_quies": round(float(meta.loc["ME1", "h6_z_adj_quies"]), 2),
        "h6_fasn_z_adj_act": round(float(meta.loc["FASN", "h6_z_adj_act"]), 2),
        "h6_fasn_z_adj_quies": round(float(meta.loc["FASN", "h6_z_adj_quies"]), 2),
        "h6_me2_z": round(float(meta.loc["ME2", "h6_stouffer_z"]), 2),
        "h6_fasn_z": round(float(meta.loc["FASN", "h6_stouffer_z"]), 2),
        "h6_sqle_z": round(float(meta.loc["SQLE", "h6_stouffer_z"]), 2),
        "h6_sqle_n_pos": int(meta.loc["SQLE", "h6_n_pos"]),
        "h6_sqle_lfc_min": round(float(h_sqle.min()), 2),
        "h6_sqle_lfc_max": round(float(h_sqle.max()), 2),
        "h6_col1a1_z": round(float(meta.loc["COL1A1", "h6_stouffer_z"]), 2),
        "h6_lum_z": round(float(meta.loc["LUM", "h6_stouffer_z"]), 2),
        "h6_timp1_z": round(float(meta.loc["TIMP1", "h6_stouffer_z"]), 2),

        # All 8 human cohorts summary & specific cohort values
        "h8_acly_pos": h8_acly_pos,
        "h8_acly_sig": h8_acly_sig,
        "h8_acss2_sig": h8_acss2_sig,
        "h8_klb_sig_neg": h8_klb_sig_neg,
        "h_gse135251_acss2_z": round(hval("GSE135251", "ACSS2", "z"), 2),
        "h_gse193066_klb_z": round(hval("GSE193066", "KLB", "z"), 2),
        "h_gse193066_klb_lfc": round(hval("GSE193066", "KLB", "lfc"), 2),

        "h_gse162694_ncase": int(h_indep[h_indep["gse"] == "GSE162694"]["n_case"].iloc[0]),
        "h_gse162694_nctrl": int(h_indep[h_indep["gse"] == "GSE162694"]["n_ctrl"].iloc[0]),
        "h_gse162694_acly_lfc": round(hval("GSE162694_indep", "ACLY", "lfc"), 2),
        "h_gse162694_acly_z": round(hval("GSE162694_indep", "ACLY", "z"), 2),
        "h_gse162694_acss2_lfc": round(hval("GSE162694_indep", "ACSS2", "lfc"), 2),
        "h_gse162694_acss2_z": round(hval("GSE162694_indep", "ACSS2", "z"), 2),
        "h_gse162694_klb_lfc": round(hval("GSE162694_indep", "KLB", "lfc"), 2),
        "h_gse162694_klb_z": round(hval("GSE162694_indep", "KLB", "z"), 2),
        "h_gse162694_klb_p": round(hval("GSE162694_indep", "KLB", "p"), 3),

        "h_gse213621_ncase": int(h_indep[h_indep["gse"] == "GSE213621"]["n_case"].iloc[0]),
        "h_gse213621_nctrl": int(h_indep[h_indep["gse"] == "GSE213621"]["n_ctrl"].iloc[0]),
        "h_gse213621_acly_lfc": round(hval("GSE213621_indep", "ACLY", "lfc"), 2),
        "h_gse213621_acly_z": round(hval("GSE213621_indep", "ACLY", "z"), 2),
        "h_gse213621_acss2_lfc": round(hval("GSE213621_indep", "ACSS2", "lfc"), 2),
        "h_gse213621_acss2_z": round(hval("GSE213621_indep", "ACSS2", "z"), 2),
        "h_gse213621_klb_lfc": round(hval("GSE213621_indep", "KLB", "lfc"), 2),
        "h_gse213621_klb_z": round(hval("GSE213621_indep", "KLB", "z"), 2),

        # Mouse 7-model discovery & 10-model total meta-analysis
        "m7_acss2_z": round(float(meta.loc["ACSS2", "m7_stouffer_z"]), 2),
        "m7_acss2_n_neg": int(meta.loc["ACSS2", "m7_n_neg"]),
        "m10_acss2_z": round(float(meta.loc["ACSS2", "m10_stouffer_z"]), 2),
        "m10_acss2_n_neg": int(meta.loc["ACSS2", "m10_n_neg"]),
        "m10_acss2_median_lfc": round(float(meta.loc["ACSS2", "m10_median_lfc"]), 2),

        "m7_klb_z": round(float(meta.loc["KLB", "m7_stouffer_z"]), 2),
        "m7_klb_n_neg": int(meta.loc["KLB", "m7_n_neg"]),
        "m7_klb_n_pos": int(meta.loc["KLB", "m7_n_pos"]),
        "m10_klb_z": round(float(meta.loc["KLB", "m10_stouffer_z"]), 2),
        "m10_klb_n_neg": int(meta.loc["KLB", "m10_n_neg"]),
        "m10_klb_median_lfc": round(float(meta.loc["KLB", "m10_median_lfc"]), 2),

        "m7_acly_z": round(float(meta.loc["ACLY", "m7_stouffer_z"]), 2),
        "m7_acly_n_neg": int(meta.loc["ACLY", "m7_n_neg"]),
        "m10_acly_z": round(float(meta.loc["ACLY", "m10_stouffer_z"]), 2),
        "m10_acly_n_neg": int(meta.loc["ACLY", "m10_n_neg"]),
        "m10_acly_median_lfc": round(float(meta.loc["ACLY", "m10_median_lfc"]), 2),

        "m7_me2_z": round(float(meta.loc["ME2", "m7_stouffer_z"]), 2),
        "m10_me2_n_pos": int(meta.loc["ME2", "m10_n_pos"]),
        "m7_fasn_z": round(float(meta.loc["FASN", "m7_stouffer_z"]), 2),
        "m10_fasn_n_pos": int(meta.loc["FASN", "m10_n_pos"]),
        "m7_acaca_z": round(float(meta.loc["ACACA", "m7_stouffer_z"]), 2),
        "m10_acaca_n_pos": int(meta.loc["ACACA", "m10_n_pos"]),
        "m7_srebf1_z": round(float(meta.loc["SREBF1", "m7_stouffer_z"]), 2),
        "m10_srebf1_n_pos": int(meta.loc["SREBF1", "m10_n_pos"]),
        "m7_sqle_z": round(float(meta.loc["SQLE", "m7_stouffer_z"]), 2),
        "m10_sqle_n_neg": int(meta.loc["SQLE", "m10_n_neg"]),
        "m7_col1a1_z": round(float(meta.loc["COL1A1", "m7_stouffer_z"]), 2),

        # Specific mouse model values
        "m_gan1_acss2_lfc": round(mval("GSE301751_GAN1", "Acss2", "lfc"), 2),
        "m_gan1_klb_lfc": round(mval("GSE301751_GAN1", "Klb", "lfc"), 2),
        "m_gan1_klb_p": round(mval("GSE301751_GAN1", "Klb", "p"), 4),
        "m_gan1_acly_lfc": round(mval("GSE301751_GAN1", "Acly", "lfc"), 2),
        "m_gan1_acly_p": round(mval("GSE301751_GAN1", "Acly", "p"), 3),
        "m_gan1_fasn_lfc": round(mval("GSE301751_GAN1", "Fasn", "lfc"), 2),

        "m_gan2_acss2_lfc": round(mval("GSE310507_GAN2", "Acss2", "lfc"), 2),
        "m_gan2_klb_lfc": round(mval("GSE310507_GAN2", "Klb", "lfc"), 2),
        "m_gan2_klb_p": round(mval("GSE310507_GAN2", "Klb", "p"), 3),
        "m_gan2_acly_lfc": round(mval("GSE310507_GAN2", "Acly", "lfc"), 2),

        "m_amln_acss2_lfc": round(mval("GSE256063_AMLN", "Acss2", "lfc"), 2),
        "m_amln_acss2_p": round(mval("GSE256063_AMLN", "Acss2", "p"), 3),
        "m_amln_klb_lfc": round(mval("GSE256063_AMLN", "Klb", "lfc"), 2),
        "m_amln_klb_p": round(mval("GSE256063_AMLN", "Klb", "p"), 3),
        "m_amln_acly_lfc": round(mval("GSE256063_AMLN", "Acly", "lfc"), 2),
        "m_amln_acly_p": round(mval("GSE256063_AMLN", "Acly", "p"), 3),
        "m_amln_fasn_lfc": round(mval("GSE256063_AMLN", "Fasn", "lfc"), 2),

        "m_ganta_acss2_lfc": round(mval("GSE316023_GAN_TA_wk23", "Acss2", "lfc"), 2),
        "m_ganta_klb_lfc": round(mval("GSE316023_GAN_TA_wk23", "Klb", "lfc"), 2),
        "m_ganta_klb_p": round(mval("GSE316023_GAN_TA_wk23", "Klb", "p"), 3),
        "m_gantn_acss2_lfc": round(mval("GSE316023_GAN_TN_wk23", "Acss2", "lfc"), 2),
        "m_gantn_acss2_p": round(mval("GSE316023_GAN_TN_wk23", "Acss2", "p"), 3),
        "m_gantn_klb_lfc": round(mval("GSE316023_GAN_TN_wk23", "Klb", "lfc"), 2),
        "m_gantn_klb_p": round(mval("GSE316023_GAN_TN_wk23", "Klb", "p"), 2),

        "m_cdahfd_acss2_lfc": round(mval("GSE120977_CDAHFD", "Acss2", "lfc"), 2),
        "m_cdahfd_acly_lfc": round(mval("GSE120977_CDAHFD", "Acly", "lfc"), 2),
        "m_cdahfd_klb_lfc": round(mval("GSE120977_CDAHFD", "Klb", "lfc"), 2),
        "m_mcd_acss2_lfc": round(mval("GSE156918_MCD", "Acss2", "lfc"), 2),
        "m_mcd_klb_lfc": round(mval("GSE156918_MCD", "Klb", "lfc"), 2),
        "m_mcd_fasn_lfc": round(mval("GSE156918_MCD", "Fasn", "lfc"), 2),
        "m_hfhs_klb_lfc": round(mval("GSE275176_HFHS", "Klb", "lfc"), 2),

        # Diet-composition control (GSE110710)
        "m_fruct_acly_lfc": round(mval("GSE110710_fructose", "Acly", "lfc"), 2),
        "m_fruct_acly_p": round(mval("GSE110710_fructose", "Acly", "p"), 3),
        "m_fruct_acss2_lfc": round(mval("GSE110710_fructose", "Acss2", "lfc"), 2),
        "m_fruct_acss2_p": round(mval("GSE110710_fructose", "Acss2", "p"), 3),
        "m_fruct_me1_lfc": round(mval("GSE110710_fructose", "Me1", "lfc"), 2),
        "m_fruct_fasn_lfc": round(mval("GSE110710_fructose", "Fasn", "lfc"), 2),
        "m_fruct_klb_lfc": round(mval("GSE110710_fructose", "Klb", "lfc"), 2),
        "m_fruct_klb_p": round(mval("GSE110710_fructose", "Klb", "p"), 2),
        "m_dext_acly_lfc": round(mval("GSE110710_dextrose", "Acly", "lfc"), 2),
        "m_dext_acss2_lfc": round(mval("GSE110710_dextrose", "Acss2", "lfc"), 2),
        "m_dext_klb_lfc": round(mval("GSE110710_dextrose", "Klb", "lfc"), 2),

        # GSE99010 single-factor arms against normal diet + oil (pools of 4 livers, 2 vs 2)
        **{f"gse99010_{tag}_{col}": round(float(arms.loc[name, col]), 2)
           for tag, name in (("wd_ccl4", "GSE99010_WD_CCl4"), ("nd_ccl4", "GSE99010_ND_CCl4_arm"),
                             ("wd_oil", "GSE99010_WD_oil_arm"))
           for col in ("srebp2_score", "acss2_lfc", "klb_lfc", "acly_lfc")},
        "gse99010_n_case": int(arms.loc["GSE99010_WD_CCl4", "n_case"]),
        "gse99010_n_ctrl": int(arms.loc["GSE99010_WD_CCl4", "n_ctrl"]),

        # SREBP2 dietary-cholesterol score & correlations
        "srebp2_chol_min": round(float(chol_sc.min()), 2),
        "srebp2_chol_max": round(float(chol_sc.max()), 2),
        "srebp2_cdahfd": round(float(sc.loc["GSE120977_CDAHFD", "srebp2_score"]), 2),
        "srebp2_mcd": round(float(sc.loc["GSE156918_MCD", "srebp2_score"]), 2),
        "srebp2_hfhs": round(float(sc.loc["GSE275176_HFHS", "srebp2_score"]), 2),
        "srebp2_hfhs_acss2_lfc": round(float(sc.loc["GSE275176_HFHS", "acss2_lfc"]), 2),
        "diet_chol_pct_hfhs": float(sc.loc["GSE275176_HFHS", "diet_chol_pct"]),
        "diet_chol_pct_high_min": float(sc.loc[sc["category"] == "cholesterol_mash", "diet_chol_pct"].min()),
        "diet_chol_pct_high_max": float(sc.loc[sc["category"] == "cholesterol_mash", "diet_chol_pct"].max()),
        "n_mouse_low_chol_models": int((sc["category"] == "low_chol_mash").sum()),
        "n_mouse_no_chol_models": int((sc["category"] == "no_chol_mash").sum()),
        "srebp2_fructose": round(float(sc.loc["GSE110710_fructose", "srebp2_score"]), 2),
        "srebp2_spearman_acly": round(float(corr.loc["acly", "spearman"]), 2),
        "srebp2_spearman_acss2": round(float(corr.loc["acss2", "spearman"]), 2),
        "srebp2_spearman_klb": round(float(corr.loc["klb", "spearman"]), 2),
        "srebp2_spearman_fasn": round(float(corr.loc["fasn", "spearman"]), 2),

        # Genome-wide 1:1 ortholog background
        "bg_n_orthologs": int(bg["n_orthologs"]),
        "bg_spearman_hz_mz": round(float(bg["spearman_hz_mz"]), 3),
        "bg_n_inversion_box": int(bg["n_inversion_box"]),
        "bg_pct_inversion_box": round(float(bg["pct_inversion_box"]), 2),
        "bg_n_reverse_box": int(bg["n_reverse_box"]),
        "bg_pct_reverse_box": round(float(bg["pct_reverse_box"]), 2),
        "bg_rank_tm7sf2": int(bg["rank_TM7SF2"]),
        "bg_rank_idi1": int(bg["rank_IDI1"]),
        "bg_rank_sqle": int(bg["rank_SQLE"]),
        "bg_rank_acly": int(bg["rank_ACLY"]),
        "bg_rank_acss2": int(bg["rank_ACSS2"]),
        "bg_rank_klb": int(bg["rank_KLB"]),

        # Composition-adjusted mouse Z scores
        "m_adj_min_n_per_group": ADJ_MIN_N,
        "m_adj_n_datasets": adj_klb["nbig"],
        "m_gan1_klb_z": round(mval("GSE301751_GAN1", "Klb", "z"), 2),
        "m_gan1_klb_z_adj_act": round(mval("GSE301751_GAN1", "Klb", "z_adj_act"), 2),
        "m_gan1_klb_z_adj_quies": round(mval("GSE301751_GAN1", "Klb", "z_adj_quies"), 2),
        "m_gan1_acss2_z": round(mval("GSE301751_GAN1", "Acss2", "z"), 2),
        "m_gan1_acss2_z_adj_act": round(mval("GSE301751_GAN1", "Acss2", "z_adj_act"), 2),
        "m_gan1_acss2_z_adj_quies": round(mval("GSE301751_GAN1", "Acss2", "z_adj_quies"), 2),
        **{f"madj_klb_{k}": v for k, v in adj_klb.items() if k != "nbig"},
        **{f"madj_acss2_{k}": v for k, v in adj_acss2.items() if k != "nbig"},
    }

    with open(HERE / "numbers.json", "w") as f:
        json.dump(nums, f, indent=2)
        f.write("\n")
    print(f"wrote {len(nums)} keys to numbers.json")


if __name__ == "__main__":
    main()
