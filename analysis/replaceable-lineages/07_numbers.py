"""Step 07: collect every number shown on the page into numbers.json (rounding and derived values computed here)."""
import json
import math

import pandas as pd

from common import HERE, RES, B_SHARE, TGRID, CONTROLS_POS, CONTROLS_NEG, LIN_MIN, LIN_RATIO, NEPC_FACTOR, CLDN18_IHC


def r(x, d=4):
    return None if x is None or (isinstance(x, float) and math.isnan(x)) else round(float(x), d)


def main():
    N = {}
    ceil = pd.read_csv(RES / "ceiling.tsv", sep="\t")
    d26 = pd.read_csv(RES / "acs2026_table1_deaths.tsv", sep="\t").set_index("site")["deaths"]
    d25 = pd.read_csv(RES / "acs2025_table1_deaths.tsv", sep="\t").set_index("site")["deaths"]

    def ce(year, mapping, b):
        x = ceil[(ceil.year == year) & (ceil.mapping == mapping) & (ceil.bshare == b)]
        assert len(x) == 1
        return x.iloc[0]

    card = ce(2026, "card_list", 1.0)
    N["deaths"] = {
        "acs2026_total": int(d26["All sites"]), "acs2025_total": int(d25["All sites"]),
        "card_ceiling_deaths": int(card.deaths), "card_ceiling_pct": r(card.share_pct),
        "card_ceiling_pct_2025": r(ce(2025, "card_list", 1.0).share_pct),
        "map_ceiling_deaths": round(float(ce(2026, "census_map_stomach_vital", B_SHARE).deaths)),
        "map_ceiling_pct": r(ce(2026, "census_map_stomach_vital", B_SHARE).share_pct),
        "map_ceiling_stomach_repl_deaths": round(float(ce(2026, "census_map_stomach_replaceable", B_SHARE).deaths)),
        "map_ceiling_stomach_repl_pct": r(ce(2026, "census_map_stomach_replaceable", B_SHARE).share_pct),
        "map_ceiling_pct_2025": r(ce(2025, "census_map_stomach_vital", B_SHARE).share_pct),
        "map_ceiling_pct_range": [r(ceil[ceil.mapping != "card_list"].share_pct.min()),
                                  r(ceil[ceil.mapping != "card_list"].share_pct.max())],
        "site_2026": {k: int(d26[k]) for k in ["Pancreas", "Breast", "Prostate", "Non-Hodgkin lymphoma", "Myeloma",
                                               "Chronic lymphocytic leukemia", "Acute lymphocytic leukemia",
                                               "Hodgkin lymphoma", "Uterine corpus", "Uterine cervix", "Ovary",
                                               "Stomach", "Melanoma of the skin", "Eye & orbit", "Thyroid", "Testis"]},
        "breast_pct_all": r(100 * d26["Breast"] / d26["All sites"]),
        "breast_plus_pancreas": int(d26["Breast"] + d26["Pancreas"]),
        "breast_plus_pancreas_pct_all": r(100 * (d26["Breast"] + d26["Pancreas"]) / d26["All sites"]),
        "b_share_nhl": B_SHARE, "b_share_range": [0.80, 0.90],
        "thyroid_pct_all": r(100 * d26["Thyroid"] / d26["All sites"]),
        "stomach_points": r(ce(2026, "census_map_stomach_replaceable", B_SHARE).share_pct -
                            ce(2026, "census_map_stomach_vital", B_SHARE).share_pct),
    }

    # ------------------------------------------------------------------ surface set and calibration
    gm = pd.read_csv(RES / "tcga_gene_map.tsv", sep="\t")
    cal = pd.read_csv(RES / "calibration.tsv", sep="\t")

    def calrow(vset, stom, bulk, T=20):
        x = cal[(cal.vset == vset) & (cal.stomach_replaceable == stom) & (cal.use_bulk == bulk) & (cal["T"] == T)]
        assert len(x) == 1
        return x.iloc[0]

    pre = calrow("STRICT", False, True)
    sc_stom = calrow("STRICT", True, False)
    sc_vital = calrow("STRICT", False, False)
    ctl = pd.read_csv(RES / "control_genes.tsv", sep="\t")

    def cv(g, stom, col):
        x = ctl[(ctl.gene == g) & (ctl.stomach_replaceable == stom)]
        assert len(x) == 1
        return x.iloc[0][col]

    N["calibration"] = {
        "n_surface_genes": int(len(gm)), "n_surface_genes_tcga": int(gm["tcga"].notna().sum()),
        "T_grid": TGRID, "T_chosen": int(pre["calibrated_T"]),
        "primary_n_pos": int(pre["n_pos_qualify"]), "primary_n_neg_fail": int(pre["n_neg_fail"]),
        "n_pos_controls": len(CONTROLS_POS), "n_neg_controls": len(CONTROLS_NEG),
        "sc_only_stomach_vital_n_pos": int(sc_vital["n_pos_qualify"]),
        "sc_only_stomach_repl_n_pos": int(sc_stom["n_pos_qualify"]),
        "sc_only_stomach_repl_n_neg_fail": int(sc_stom["n_neg_fail"]),
        "all_settings_chosen_T": sorted(set(int(x) for x in cal["calibrated_T"])),
        "CD19_bulk_vital": r(cv("CD19", False, "vital_bulk_max"), 1),
        "MS4A1_bulk_vital": r(cv("MS4A1", False, "vital_bulk_max"), 1),
        "TNFRSF17_sc_vital": r(cv("TNFRSF17", False, "vital_sc_max"), 1),
        "TNFRSF17_bulk_vital": r(cv("TNFRSF17", False, "vital_bulk_max"), 1),
        "GPRC5D_lineage": r(cv("GPRC5D", False, "lineage_max"), 1),
        "GPRC5D_sc_vital": r(cv("GPRC5D", False, "vital_sc_max"), 1),
        "MS4A1_sc_vital_stomach_repl": r(cv("MS4A1", True, "vital_sc_max"), 1),
        "TNFRSF17_sc_vital_stomach_repl": r(cv("TNFRSF17", True, "vital_sc_max"), 1),
        "CD19_sc_vital_stomach_repl": r(cv("CD19", True, "vital_sc_max"), 1),
        "KLK2_sc_vital": r(cv("KLK2", False, "vital_sc_max"), 1),
        "KLK2_lineage": r(cv("KLK2", False, "lineage_max"), 1),
        "TSHR_sc_vital": r(cv("TSHR", False, "vital_sc_max"), 1),
        "TSHR_n_vital_cell_types_above_20": len(str(cv("TSHR", False, "vital_sc_above_20")).split(";")),
        "CLDN18_sc_vital_stomach_repl": r(cv("CLDN18", True, "vital_sc_max"), 1),
        "FOLH1_sc_vital": r(cv("FOLH1", False, "vital_sc_max"), 1),
        "ERBB2_sc_vital": r(cv("ERBB2", False, "vital_sc_max"), 1),
        "lineage_min": LIN_MIN, "lineage_ratio": LIN_RATIO,
    }

    # ------------------------------------------------------------------ census
    summ = pd.read_csv(RES / "census_summary.tsv", sep="\t")
    at20 = summ[summ["T"] == 20]
    sc = pd.read_csv(RES / "final_scenarios.tsv", sep="\t")

    def s(name, year=2026, b=B_SHARE, col="share_pct"):
        x = sc[(sc.scenario == name) & (sc.deaths_source == f"ACS{year}") & (sc.bcell_share_NHL == b)]
        assert len(x) == 1, name
        return float(x.iloc[0][col])

    post = sc[sc.scenario != "S0_primary"]
    lo, hi = float(post.share_pct.min()), float(post.share_pct.max())
    sites = pd.read_csv(RES / "scenario_sites.tsv", sep="\t")
    s3 = sites[sites.scenario == "S3_calibrated_variant"]
    s3g = s3.groupby("group")[["deaths", "covered"]].sum()
    s4 = sites[sites.scenario == "S4_CLDN18.2_high_IHC"]
    cov = pd.read_csv(RES / "coverage_by_site.tsv", sep="\t")
    cv = cov[(cov.vset == "STRICT") & cov.stomach_replaceable & (cov["T"] == 20) & ~cov.use_bulk & (cov.thr == 8)]
    cv_part = cv[cv.n_measured < cv.n_tumours]     # best gene without an EB++ value in some tumours
    N["census"] = {
        "primary_deaths": round(s("S0_primary", col="deaths")), "primary_pct": r(s("S0_primary")),
        "primary_pct_2025": r(s("S0_primary", 2025)),
        "grid_T20_range_pct": [r(min(at20.share_best.min(), at20.share_any.min())),
                               r(max(at20.share_best.max(), at20.share_any.max()))],
        "grid_T20_n_settings": int(len(at20)),
        "minus_cuzd1_pct": r(s("S1_minus_CUZD1")), "prostate_x083_pct": r(s("S2_prostate_x0.83")),
        "calibrated_variant_pct": r(s("S3_calibrated_variant")),
        "calibrated_variant_deaths": round(s("S3_calibrated_variant", col="deaths")),
        "calibrated_variant_ceiling_deaths": round(s("S3_calibrated_variant", col="organ_deaths")),
        "calibrated_variant_ceiling_pct": r(s("S3_calibrated_variant", col="organ_ceiling_pct")),
        "cldn18_low_pct": r(s("S4_CLDN18.2_low_IHC")), "cldn18_high_pct": r(s("S4_CLDN18.2_high_IHC")),
        "cldn18_high_deaths": round(s("S4_CLDN18.2_high_IHC", col="deaths")),
        "cldn18_bulk_pct": r(s("S4_CLDN18.2_TCGA_bulk_proxy")),
        "adjusted_range_pct": [r(lo), r(hi)], "claim_range_pct": [math.floor(round(lo, 1)), math.ceil(round(hi, 1))],   # integer bracket of the range shown to 0.1
        "adjusted_n_rows": int(len(post)),
        "nepc_factor": NEPC_FACTOR,
        "cldn18_ihc": [CLDN18_IHC["low_IHC"], CLDN18_IHC["high_IHC"]],
        "covered_share_b_plasma_prostate_pct": r(100 * (s3g.loc["B and plasma cells", "covered"] +
                                                        s3g.loc["Prostate", "covered"]) / s3g["covered"].sum()),
        "calibrated_variant_by_group": {g: {"deaths": round(float(v.deaths)), "covered": round(float(v.covered)),
                                            "pct_of_group": r(100 * v.covered / v.deaths, 2)}
                                        for g, v in s3g.iterrows()},
        "pancreas_cldn18_high_covered": round(float(s4[s4.site == "Pancreas"].covered.iloc[0])),
        "calibrated_variant_frac_by_site": {x.site: r(x.frac) for x in s3.itertuples()},
        "calibrated_variant_partly_measured": {x.site: {"gene": x.best_gene, "n_tumours": int(x.n_tumours),
                                                        "n_measured": int(x.n_measured),
                                                        "n_without_value": int(x.n_tumours - x.n_measured)}
                                               for x in cv_part.itertuples()},
        "lineage_over_covered_ratio": r(s("S3_calibrated_variant", col="organ_deaths") /
                                        s("S3_calibrated_variant", col="deaths"), 2),
    }

    # ------------------------------------------------------------------ tumour-intrinsic diagnostics
    ph = pd.read_csv(RES / "tumor_intrinsic.tsv", sep="\t", dtype={"code": str})

    def p(cohort, gene, col, code="01"):
        x = ph[(ph.cohort == cohort) & (ph.gene == gene) & (ph.code == code)]
        assert len(x) == 1, (cohort, gene)
        return float(x.iloc[0][col])

    N["diagnostics"] = {
        "paad_n": int(p("PAAD", "CUZD1", "n")), "paad_n_with_purity": int(p("PAAD", "CUZD1", "n_with_purity")),
        "paad_n_purity_ge0_5": int(p("PAAD", "CUZD1", "n_purity_ge0_5")),
        "cuzd1_rho_prss1": r(p("PAAD", "CUZD1", "spearman_vs_PRSS1"), 3),
        "cuzd1_rho_cpa1": r(p("PAAD", "CUZD1", "spearman_vs_CPA1"), 3),
        "cuzd1_rho_cela3a": r(p("PAAD", "CUZD1", "spearman_vs_CELA3A"), 3),
        "cuzd1_rho_purity": r(p("PAAD", "CUZD1", "spearman_vs_purity"), 2),
        "cuzd1_frac_all": r(p("PAAD", "CUZD1", "frac_pos"), 4),
        "cuzd1_frac_purity_ge0_5": r(p("PAAD", "CUZD1", "frac_pos_purity_ge0_5"), 4),
        "kiss1r_frac": r(p("PAAD", "KISS1R", "frac_pos"), 4),
        "kiss1r_rho_acinar_max_abs": r(max(abs(p("PAAD", "KISS1R", "spearman_vs_" + a))
                                           for a in ["PRSS1", "CPA1", "CELA3A"]), 3),
        "cldn18_paad_frac": r(p("PAAD", "CLDN18", "frac_pos"), 4),
        "cldn18_paad_frac_purity_ge0_5": r(p("PAAD", "CLDN18", "frac_pos_purity_ge0_5"), 4),
        "cldn18_rho_acinar_max": r(max(p("PAAD", "CLDN18", "spearman_vs_" + a) for a in ["PRSS1", "CPA1", "CELA3A"]),
                                   3),
        "brca_n": int(p("BRCA", "KLK2", "n")),
        "breast_btn1a1_frac": r(p("BRCA", "BTN1A1", "frac_pos"), 4),
        "breast_klk2_frac": r(p("BRCA", "KLK2", "frac_pos"), 4),
        "breast_p2rx2_frac": r(p("BRCA", "P2RX2", "frac_pos"), 4),
        "breast_best_rho_purity": [r(p("BRCA", g, "spearman_vs_purity"), 2) for g in ["BTN1A1", "KLK2", "P2RX2"]],
        "prad_n": int(p("PRAD", "KLK2", "n")), "klk2_prad_frac": r(p("PRAD", "KLK2", "frac_pos"), 4),
        "thca_n": int(p("THCA", "TSHR", "n")), "tshr_thca_frac": r(p("THCA", "TSHR", "frac_pos"), 4),
        "skcm_met_n": int(p("SKCM", "TYR", "n", "06")), "tyr_skcm_met_frac": r(p("SKCM", "TYR", "frac_pos", "06"), 4),
        "dlbc_n": int(p("DLBC", "CD19", "n")),
        "stad_mucl3_frac": r(p("STAD", "MUCL3", "frac_pos"), 4),
        "tgct_s1pr2_frac": r(p("TGCT", "S1PR2", "frac_pos"), 4),
        "ov_n": int(p("OV", "SLC38A8", "n")), "ov_slc38a8_frac": r(p("OV", "SLC38A8", "frac_pos"), 4),
        "ucec_cldn22_frac": r(p("UCEC", "CLDN22", "frac_pos"), 4),
        "tumour_threshold_log2": 8, "purity_cut": 0.5,
    }
    with open(HERE / "numbers.json", "w") as f:
        json.dump(N, f, indent=1, sort_keys=True)
        f.write("\n")
    print(json.dumps(N, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
