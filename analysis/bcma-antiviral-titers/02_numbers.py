"""Build analysis/bcma-antiviral-titers/numbers.json from results/ tables."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def row(df, **kw):
    m = pd.Series(True, index=df.index)
    for k, v in kw.items():
        m &= df[k] == v
    sub = df[m]
    if len(sub) != 1:
        raise RuntimeError(f"expected 1 row for {kw}, got {len(sub)}")
    return sub.iloc[0]


def main():
    cal = pd.read_csv(RES / "calibration_figS7.tsv", sep="\t")
    loss = pd.read_csv(RES / "loss_summary.tsv", sep="\t")
    comp = pd.read_csv(RES / "group_comparisons.tsv", sep="\t")
    hr = pd.read_csv(RES / "bcma_6mo_headroom.tsv", sep="\t")
    pp = pd.read_csv(RES / "per_pathogen_6mo.tsv", sep="\t")
    pt = pd.read_csv(RES / "patient_6mo.tsv", sep="\t")
    ivig = pd.read_csv(RES / "ivig_sensitivity.tsv", sep="\t")

    b6 = row(loss, source="FigS11a_l_no_vax", target="BCMA", tp="6mo", subset="all11")
    b6v = row(loss, source="FigS11a_l_no_vax", target="BCMA", tp="6mo", subset="viral8")
    b12 = row(loss, source="FigS11a_l_no_vax", target="BCMA", tp="1yr", subset="all11")
    b12v = row(loss, source="FigS11a_l_no_vax", target="BCMA", tp="1yr", subset="viral8")
    c6 = row(loss, source="FigS11a_l_no_vax", target="CD19/20", tp="6mo", subset="all11")
    c6v = row(loss, source="FigS11a_l_no_vax", target="CD19/20", tp="6mo", subset="viral8")
    c12 = row(loss, source="FigS11a_l_no_vax", target="CD19/20", tp="1yr", subset="all11")
    c12v = row(loss, source="FigS11a_l_no_vax", target="CD19/20", tp="1yr", subset="viral8")

    b6_all = row(loss, source="Fig3a_l_all", target="BCMA", tp="6mo", subset="all11")
    b12_all = row(loss, source="Fig3a_l_all", target="BCMA", tp="1yr", subset="all11")
    c6_all = row(loss, source="Fig3a_l_all", target="CD19/20", tp="6mo", subset="all11")

    g6 = row(comp, tp="6mo", subset="all11")
    g6v = row(comp, tp="6mo", subset="viral8")
    g12 = row(comp, tp="1yr", subset="all11")

    h_lo = row(hr, bin="<3x")
    h_mid = row(hr, bin="3x-10x")
    h_hi = row(hr, bin=">=10x")

    tet = row(pp, target="BCMA", pathogen="Tetanus")
    vzv = row(pp, target="BCMA", pathogen="VZV")
    hib = row(pp, target="BCMA", pathogen="HiB")
    rub = row(pp, target="BCMA", pathogen="Rubella")
    p1 = row(pp, target="BCMA", pathogen="Polio 1")
    p3 = row(pp, target="BCMA", pathogen="Polio 3")
    mea = row(pp, target="BCMA", pathogen="Measles")

    iv6_8 = row(ivig, tp="6mo", window="ivig_8_to_16wk")
    iv6_1y = row(ivig, tp="6mo", window="ivig_prior_1yr")
    iv12_1y = row(ivig, tp="1yr", window="ivig_prior_1yr")

    pp_b = pp[pp["target"] == "BCMA"]
    vr = pd.read_csv(RES / "value_range.tsv", sep="\t")
    pairs = pd.read_csv(RES / "pairs_baseline_protected.tsv", sep="\t")
    pairs6_b = pairs[(pairs["target"] == "BCMA") & (pairs["tp"] == "6mo")]
    pt_b = pt[pt["target"] == "BCMA"]
    max_pt_lost = int(pt_b.iloc[0]["n_lost"])
    max_pt_n = int(pt_b.iloc[0]["n_baseline_protected"])
    n_pt_zero_loss = int((pt_b["n_lost"] == 0).sum())

    nums = {
        "calibration_cells": int(len(cal)),
        "calibration_mismatches": int(cal["den_diff"].abs().sum() + cal["num_diff"].abs().sum()),
        "n_pathogens_total": int(pp_b["pathogen"].nunique()),
        "n_pathogens_viral": int(pp_b.loc[pp_b["kind"] == "viral", "pathogen"].nunique()),
        "n_pathogens_bacterial": int(pp_b.loc[pp_b["kind"] == "bacterial", "pathogen"].nunique()),
        "bcma_6mo_post_zero_n": int(pairs6_b["post_recorded_zero"].sum()),
        "polio_max_recordable_fall": round(float(vr.loc[vr["pathogen"].str.startswith("Polio"), "max_recordable_fall"].max()), 1),

        # Primary 6-month outcomes (FigS11a_l, no intervening vaccination)
        "bcma_6mo_patients": int(b6["n_patients"]),
        "bcma_6mo_pairs": int(b6["n_pairs"]),
        "bcma_6mo_lost": int(b6["n_lost"]),
        "bcma_6mo_retained": int(b6["n_pairs"] - b6["n_lost"]),
        "bcma_6mo_loss_pct": round(float(b6["loss_prop"]) * 100, 1),
        "bcma_6mo_wilson_lo_pct": round(float(b6["wilson_lo"]) * 100, 1),
        "bcma_6mo_wilson_hi_pct": round(float(b6["wilson_hi"]) * 100, 1),
        "bcma_6mo_boot_lo_pct": round(float(b6["boot_lo"]) * 100, 1),
        "bcma_6mo_boot_hi_pct": round(float(b6["boot_hi"]) * 100, 1),

        "cd19_6mo_patients": int(c6["n_patients"]),
        "cd19_6mo_pairs": int(c6["n_pairs"]),
        "cd19_6mo_lost": int(c6["n_lost"]),
        "cd19_6mo_loss_pct": round(float(c6["loss_prop"]) * 100, 1),
        "cd19_6mo_wilson_lo_pct": round(float(c6["wilson_lo"]) * 100, 1),
        "cd19_6mo_wilson_hi_pct": round(float(c6["wilson_hi"]) * 100, 1),
        "cd19_6mo_boot_lo_pct": round(float(c6["boot_lo"]) * 100, 1),
        "cd19_6mo_boot_hi_pct": round(float(c6["boot_hi"]) * 100, 1),

        "comp_6mo_or": round(float(g6["odds_ratio"]), 1),
        "comp_6mo_fisher_p": float(g6["fisher_p"]),
        "comp_6mo_fold_mwu_p": float(g6["fold_mwu_p"]),
        "comp_6mo_pt_mean_bcma_pct": round(float(g6["patient_mean_loss_bcma"]) * 100, 1),
        "comp_6mo_pt_mean_cd19_pct": round(float(g6["patient_mean_loss_cd19"]) * 100, 1),
        "comp_6mo_pt_mwu_p": float(g6["patient_mwu_p"]),

        # Viral-only 6 months
        "bcma_6mo_viral_pairs": int(b6v["n_pairs"]),
        "bcma_6mo_viral_lost": int(b6v["n_lost"]),
        "bcma_6mo_viral_loss_pct": round(float(b6v["loss_prop"]) * 100, 1),
        "bcma_6mo_viral_wilson_lo_pct": round(float(b6v["wilson_lo"]) * 100, 1),
        "bcma_6mo_viral_wilson_hi_pct": round(float(b6v["wilson_hi"]) * 100, 1),
        "cd19_6mo_viral_pairs": int(c6v["n_pairs"]),
        "cd19_6mo_viral_lost": int(c6v["n_lost"]),
        "cd19_6mo_viral_loss_pct": round(float(c6v["loss_prop"]) * 100, 1),
        "cd19_6mo_viral_wilson_lo_pct": round(float(c6v["wilson_lo"]) * 100, 1),
        "cd19_6mo_viral_wilson_hi_pct": round(float(c6v["wilson_hi"]) * 100, 1),
        "comp_6mo_viral_or": round(float(g6v["odds_ratio"]), 1),
        "comp_6mo_viral_fisher_p": float(g6v["fisher_p"]),

        # 1-year outcomes
        "bcma_1yr_patients": int(b12["n_patients"]),
        "bcma_1yr_pairs": int(b12["n_pairs"]),
        "bcma_1yr_lost": int(b12["n_lost"]),
        "bcma_1yr_loss_pct": round(float(b12["loss_prop"]) * 100, 1),
        "bcma_1yr_wilson_lo_pct": round(float(b12["wilson_lo"]) * 100, 1),
        "bcma_1yr_wilson_hi_pct": round(float(b12["wilson_hi"]) * 100, 1),
        "bcma_1yr_viral_pairs": int(b12v["n_pairs"]),
        "bcma_1yr_viral_lost": int(b12v["n_lost"]),
        "bcma_1yr_viral_loss_pct": round(float(b12v["loss_prop"]) * 100, 1),
        "bcma_1yr_pts_lost_all": int(b12["pts_lost_all"]),

        "cd19_1yr_patients": int(c12["n_patients"]),
        "cd19_1yr_pairs": int(c12["n_pairs"]),
        "cd19_1yr_lost": int(c12["n_lost"]),
        "cd19_1yr_loss_pct": round(float(c12["loss_prop"]) * 100, 1),
        "cd19_1yr_wilson_lo_pct": round(float(c12["wilson_lo"]) * 100, 1),
        "cd19_1yr_wilson_hi_pct": round(float(c12["wilson_hi"]) * 100, 1),
        "cd19_1yr_viral_pairs": int(c12v["n_pairs"]),
        "cd19_1yr_viral_lost": int(c12v["n_lost"]),
        "cd19_1yr_viral_loss_pct": round(float(c12v["loss_prop"]) * 100, 1),
        "comp_1yr_or": round(float(g12["odds_ratio"]), 1),
        "comp_1yr_fisher_p": float(g12["fisher_p"]),

        # Fold-change depth (6mo)
        "bcma_6mo_median_fold": round(float(b6["median_fold"]), 2),
        "bcma_6mo_median_drop_fold": round(1.0 / float(b6["median_fold"]), 1),
        "bcma_6mo_iqr_lo": round(float(b6["iqr_lo"]), 2),
        "bcma_6mo_iqr_hi": round(float(b6["iqr_hi"]), 2),
        "cd19_6mo_median_fold": round(float(c6["median_fold"]), 2),
        "cd19_6mo_iqr_lo": round(float(c6["iqr_lo"]), 2),
        "cd19_6mo_iqr_hi": round(float(c6["iqr_hi"]), 2),

        "bcma_6mo_fall_ge2x_n": int(b6["n_fall_ge2x"]),
        "bcma_6mo_fall_ge2x_pct": round(float(b6["frac_fall_ge2x"]) * 100, 1),
        "bcma_6mo_fall_ge10x_n": int(b6["n_fall_ge10x"]),
        "bcma_6mo_fall_ge10x_pct": round(float(b6["frac_fall_ge10x"]) * 100, 1),
        "bcma_6mo_fall_ge40x_n": int(b6["n_fall_ge40x"]),
        "bcma_6mo_fall_ge40x_pct": round(float(b6["frac_fall_ge40x"]) * 100, 1),
        "bcma_6mo_viral_fall_ge10x_n": int(b6v["n_fall_ge10x"]),
        "bcma_6mo_viral_fall_ge10x_pct": round(float(b6v["frac_fall_ge10x"]) * 100, 1),
        "bcma_6mo_viral_fall_ge40x_n": int(b6v["n_fall_ge40x"]),
        "bcma_6mo_viral_fall_ge40x_pct": round(float(b6v["frac_fall_ge40x"]) * 100, 1),
        "bcma_6mo_rise_gt1x_n": int(b6["n_rise_gt1x"]),
        "bcma_6mo_rise_gt1x_pct": round(float(b6["frac_rise_gt1x"]) * 100, 1),
        "bcma_6mo_rise_ge2x_n": int(b6["n_rise_ge2x"]),
        "bcma_6mo_rise_ge2x_pct": round(float(b6["frac_rise_ge2x"]) * 100, 1),

        "cd19_6mo_fall_ge2x_n": int(c6["n_fall_ge2x"]),
        "cd19_6mo_fall_ge2x_pct": round(float(c6["frac_fall_ge2x"]) * 100, 1),
        "cd19_6mo_fall_ge10x_n": int(c6["n_fall_ge10x"]),
        "cd19_6mo_fall_ge10x_pct": round(float(c6["frac_fall_ge10x"]) * 100, 1),
        "cd19_6mo_fall_ge40x_n": int(c6["n_fall_ge40x"]),
        "cd19_6mo_fall_ge40x_pct": round(float(c6["frac_fall_ge40x"]) * 100, 1),
        "cd19_6mo_rise_gt1x_pct": round(float(c6["frac_rise_gt1x"]) * 100, 1),
        "cd19_6mo_rise_ge2x_pct": round(float(c6["frac_rise_ge2x"]) * 100, 1),

        # Patient-level heterogeneity (6mo, all 11)
        "bcma_6mo_pts_lost_ge1": int(b6["pts_lost_ge1"]),
        "bcma_6mo_pts_lost_ge50pct": int(b6["pts_lost_ge50pct"]),
        "bcma_6mo_pts_lost_all": int(b6["pts_lost_all"]),
        "bcma_6mo_pts_zero_loss": n_pt_zero_loss,
        "bcma_6mo_max_pt_lost": max_pt_lost,
        "bcma_6mo_max_pt_n": max_pt_n,
        "bcma_6mo_viral_pts_lost_all": int(b6v["pts_lost_all"]),
        "cd19_6mo_pts_lost_ge1": int(c6["pts_lost_ge1"]),
        "cd19_6mo_pts_lost_ge50pct": int(c6["pts_lost_ge50pct"]),
        "cd19_6mo_pts_lost_all": int(c6["pts_lost_all"]),

        # Baseline headroom bins (BCMA 6mo)
        "hr_lt3_pairs": int(h_lo["n_pairs"]),
        "hr_lt3_lost": int(h_lo["n_lost"]),
        "hr_lt3_loss_pct": round(float(h_lo["loss_prop"]) * 100, 1),
        "hr_3to10_pairs": int(h_mid["n_pairs"]),
        "hr_3to10_lost": int(h_mid["n_lost"]),
        "hr_3to10_loss_pct": round(float(h_mid["loss_prop"]) * 100, 1),
        "hr_ge10_pairs": int(h_hi["n_pairs"]),
        "hr_ge10_lost": int(h_hi["n_lost"]),
        "hr_ge10_loss_pct": round(float(h_hi["loss_prop"]) * 100, 1),
        "hr_ge10_median_fold": round(float(h_hi["median_fold"]), 2),

        # Named per-pathogen examples (BCMA 6mo)
        "tetanus_n": int(tet["n_pairs"]),
        "tetanus_lost": int(tet["n_lost"]),
        "tetanus_med_headroom": round(float(tet["median_headroom"]), 1),
        "tetanus_med_fold": round(float(tet["median_fold"]), 2),
        "vzv_n": int(vzv["n_pairs"]),
        "vzv_lost": int(vzv["n_lost"]),
        "vzv_med_headroom": round(float(vzv["median_headroom"]), 1),
        "hib_n": int(hib["n_pairs"]),
        "hib_lost": int(hib["n_lost"]),
        "hib_med_headroom": round(float(hib["median_headroom"]), 1),
        "rubella_n": int(rub["n_pairs"]),
        "rubella_lost": int(rub["n_lost"]),
        "rubella_med_headroom": round(float(rub["median_headroom"]), 1),
        "rubella_med_fold": round(float(rub["median_fold"]), 2),
        "polio1_n": int(p1["n_pairs"]),
        "polio1_lost": int(p1["n_lost"]),
        "polio3_n": int(p3["n_pairs"]),
        "polio3_lost": int(p3["n_lost"]),
        "measles_n": int(mea["n_pairs"]),
        "measles_lost": int(mea["n_lost"]),

        # Sensitivity: including vaccinated observations (Fig3a_l)
        "all_obs_bcma_6mo_patients": int(b6_all["n_patients"]),
        "all_obs_bcma_6mo_pairs": int(b6_all["n_pairs"]),
        "all_obs_bcma_6mo_lost": int(b6_all["n_lost"]),
        "all_obs_bcma_6mo_loss_pct": round(float(b6_all["loss_prop"]) * 100, 1),
        "all_obs_bcma_1yr_pairs": int(b12_all["n_pairs"]),
        "all_obs_bcma_1yr_lost": int(b12_all["n_lost"]),
        "all_obs_bcma_1yr_loss_pct": round(float(b12_all["loss_prop"]) * 100, 1),
        "all_obs_cd19_6mo_pairs": int(c6_all["n_pairs"]),
        "all_obs_cd19_6mo_lost": int(c6_all["n_lost"]),
        "all_obs_cd19_6mo_loss_pct": round(float(c6_all["loss_prop"]) * 100, 1),

        # IVIG worst-case bounds
        "ivig_6mo_8to16wk_k": int(iv6_8["k_patients"]),
        "ivig_6mo_8to16wk_wc_lost": int(iv6_8["worst_case_lost"]),
        "ivig_6mo_8to16wk_wc_pct": round(float(iv6_8["worst_case_prop"]) * 100, 1),
        "ivig_6mo_1yr_k": int(iv6_1y["k_patients"]),
        "ivig_6mo_1yr_wc_lost": int(iv6_1y["worst_case_lost"]),
        "ivig_6mo_1yr_wc_pct": round(float(iv6_1y["worst_case_prop"]) * 100, 1),
        "ivig_1yr_1yr_wc_pct": round(float(iv12_1y["worst_case_prop"]) * 100, 1),
    }

    # Who fills the >=10x headroom bin (same bins as 01_analyze_hicar.py): anti-tetanus titers sit far above
    # their cutoff and none were lost, so the bin is also checked without them.
    h = pairs6_b["headroom"].round(6)
    hi = pairs6_b[h >= 10.0]
    if len(hi) != nums["hr_ge10_pairs"] or int(hi["lost"].sum()) != nums["hr_ge10_lost"]:
        raise RuntimeError("headroom >=10x bin does not match bcma_6mo_headroom.tsv")
    hi_tet = hi[hi["pathogen3"] == "Tetanus"]
    hi_not = hi[hi["pathogen3"] != "Tetanus"]
    hi_vir = hi[hi["kind"] == "viral"]
    lo = pairs6_b[h < 3.0]
    mid = pairs6_b[(h >= 3.0) & (h < 10.0)]
    if len(lo) != nums["hr_lt3_pairs"] or len(mid) != nums["hr_3to10_pairs"]:
        raise RuntimeError("headroom <3x or 3x-10x bin does not match bcma_6mo_headroom.tsv")
    lo_vir, mid_vir = lo[lo["kind"] == "viral"], mid[mid["kind"] == "viral"]
    nums.update({
        "hr_ge10_tetanus_pairs": int(len(hi_tet)),
        "hr_ge10_tetanus_lost": int(hi_tet["lost"].sum()),
        "hr_ge10_non_tetanus_pairs": int(len(hi_not)),
        "hr_ge10_non_tetanus_lost": int(hi_not["lost"].sum()),
        "hr_ge10_non_tetanus_loss_pct": round(100 * float(hi_not["lost"].mean()), 1),
        "hr_ge10_non_tetanus_median_fold": round(float(hi_not["fold"].median()), 2),
        "hr_ge10_viral_pairs": int(len(hi_vir)),
        "hr_ge10_viral_lost": int(hi_vir["lost"].sum()),
        "hr_ge10_viral_loss_pct": round(100 * float(hi_vir["lost"].mean()), 1),
        "hr_lt3_median_fold": round(float(lo["fold"].median()), 2),
        "hr_lt3_viral_pairs": int(len(lo_vir)),
        "hr_lt3_viral_lost": int(lo_vir["lost"].sum()),
        "hr_lt3_viral_loss_pct": round(100 * float(lo_vir["lost"].mean()), 1),
        "hr_3to10_viral_pairs": int(len(mid_vir)),
        "hr_3to10_viral_lost": int(mid_vir["lost"].sum()),
        "hr_3to10_viral_loss_pct": round(100 * float(mid_vir["lost"].mean()), 1),
    })

    with open(HERE / "numbers.json", "w") as f:
        json.dump(nums, f, indent=2)
        f.write("\n")
    print(f"wrote {len(nums)} keys to numbers.json")


if __name__ == "__main__":
    main()
