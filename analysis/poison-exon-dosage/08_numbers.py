"""Step 08. Collect every number shown on the page into numbers.json (from results/ only)."""
import json

import numpy as np
import pandas as pd
import scipy.stats as st

from common import HERE, RES


def kv(name):
    t = pd.read_csv(RES / name, sep="\t", dtype=str)
    return dict(zip(t.key, t.value))


def r(x, sig=6):
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    x = float(x)
    if not np.isfinite(x):
        return None
    return float(f"{x:.{sig}g}")


def main():
    N = {}
    # ---------------------------------------------------------------- CCLE breadth
    c = kv("ccle_calibration.tsv")
    for s_ in ("NSE", "CTRL"):
        p = s_.lower()
        N[f"{p}_tested"] = int(c[f"{s_}_tested"])
        N[f"{p}_genes"] = int(c[f"{s_}_genes"])
        N[f"{p}_not_converged"] = int(c[f"{s_}_not_converged"])
        N[f"{p}_frac_t_gt3"] = r(c[f"{s_}_frac_t_gt3"])
        N[f"{p}_null_frac_t_gt3"] = r(c[f"{s_}_null_frac_t_gt3"])
        N[f"{p}_frac_t_lt_minus3"] = r(c[f"{s_}_frac_t_lt-3"])
        N[f"{p}_null_frac_t_lt_minus3"] = r(c[f"{s_}_null_frac_t_lt-3"])
        N[f"{p}_t_gt3_obs"] = int(c[f"{s_}_t_gt3_obs"])
        N[f"{p}_t_gt3_exp"] = r(c[f"{s_}_t_gt3_exp"])
        N[f"{p}_t_gt3_excess"] = r(int(c[f"{s_}_t_gt3_obs"]) - float(c[f"{s_}_t_gt3_exp"]))
        N[f"{p}_t_gt3_fdr"] = r(c[f"{s_}_t_gt3_fdr"])
        N[f"{p}_null_robust_sd"] = r(c[f"{s_}_null_robust_sd"])
        N[f"{p}_fdr05_n"] = int(c[f"{s_}_fdr05_n"])
        N[f"{p}_fdr05_genes"] = int(c[f"{s_}_fdr05_genes"])
        thr = float(c[f"{s_}_fdr05_threshold"])
        N[f"{p}_fdr05_threshold"] = r(thr) if np.isfinite(thr) else None
    N["nominal_frac_t_gt3"] = r(st.norm.sf(3))
    # the whole NMD-sensitive set called in HeLa (01_nmd_calls.py), of which nse_tested could be fitted in CCLE
    nj = pd.read_csv(RES / "nmd_junctions.tsv", sep="\t", usecols=["set", "gene"])
    N["nse_called"] = int((nj["set"] == "NSE").sum())
    N["nse_called_genes"] = int(nj.loc[nj["set"] == "NSE", "gene"].nunique())
    N["genes_tested"] = int(c["genes_tested"])
    N["base_rate_all_genes"] = r(c["base_rate_all_genes"])
    N["base_rate_matched_pass"] = int(c["base_rate_matched_pass"])
    N["base_rate_matched_n"] = int(c["base_rate_matched_n"])
    N["base_rate_matched"] = r(c["base_rate_matched"])
    N["sr_controls_listed"] = int(c["sr_controls_listed"])
    N["sr_controls_testable"] = int(c["sr_controls_testable"])
    N["sr_controls_pass"] = int(c["sr_controls_pass"])
    N["sr_controls_fail"] = c["sr_controls_fail"]
    N["son_rank_among_responsive"] = int(c["son_rank_among_responsive"])
    N["responsive_hi_genes"] = int(c["responsive_hi_genes"])
    N["responsive_hi_gene_list"] = c["responsive_hi_gene_list"]
    sr = pd.read_csv(RES / "ccle_sr_controls.tsv", sep="\t")
    N["sr_control_t"] = {g: r(t, 4) for g, t in zip(sr.gene, sr.t)}
    # ---------------------------------------------------------------- SON in CCLE
    ch = pd.read_csv(RES / "ccle_son_checks.tsv", sep="\t").set_index("check")
    a = ch.loc["all"]
    N.update(son_ccle_beta=r(a.beta), son_ccle_t=r(a.t), son_ccle_lines=int(a.n_lines), son_ccle_ci_lo=r(a.ci_lo),
             son_ccle_ci_hi=r(a.ci_hi), son_ccle_t_hc0=r(a.t_hc0))
    loo = ch[ch.index.str.startswith("without ") & (ch.index != "without the ploidy covariate")]
    N.update(son_ccle_loo_n=len(loo), son_ccle_loo_t_min=r(loo.t.min()), son_ccle_loo_t_max=r(loo.t.max()),
             son_ccle_loo_beta_min=r(loo.beta.min()), son_ccle_loo_beta_max=r(loo.beta.max()))
    for lab, k in (("losses", "copy ratio <= 1 (losses)"), ("gains", "copy ratio >= 1 (gains)")):
        N[f"son_ccle_{lab}_beta"], N[f"son_ccle_{lab}_t"], N[f"son_ccle_{lab}_lines"] = (
            r(ch.loc[k, "beta"]), r(ch.loc[k, "t"]), int(ch.loc[k, "n_lines"]))
    lines = pd.read_csv(RES / "ccle_son_lines.tsv", sep="\t")
    N["ccle_lines_matched"] = len(lines)
    ok = lines.den >= 20
    N["son_ccle_lines_with_reads"] = int(ok.sum())
    N["son_ccle_pooled_share"] = r(lines.exit[ok].sum() / lines.den[ok].sum())
    rd = pd.read_csv(RES / "ccle_son_reads.tsv", sep="\t").set_index("reads")
    for lab, k in (("poison", "poison (exit junction)"), ("productive", "productive (skipping junction)"),
                   ("both", "both")):
        N[f"son_reads_{lab}_slope"] = r(rd.loc[k, "slope"])
        N[f"son_reads_{lab}_ci_lo"] = r(rd.loc[k, "ci_lo"])
        N[f"son_reads_{lab}_ci_hi"] = r(rd.loc[k, "ci_hi"])
    N["son_reads_lines"] = int(rd.n_lines.iloc[0])
    N["son_reads_control_junctions"] = int(rd.control_junctions.iloc[0])
    # the same read slope for other genes (summed control-junction reads): median, quartiles, SON's percentile
    N["son_reads_genes_compared"] = int(rd.genes_compared.iloc[0])
    N["son_reads_gene_slope_median"] = r(rd.gene_slope_median.iloc[0])
    N["son_reads_gene_slope_q25"] = r(rd.gene_slope_q25.iloc[0])
    N["son_reads_gene_slope_q75"] = r(rd.gene_slope_q75.iloc[0])
    N["son_reads_productive_percentile"] = r(rd.loc["productive (skipping junction)", "percentile_among_genes"])
    N["son_reads_both_percentile"] = r(rd.loc["both", "percentile_among_genes"])
    # productive output for 1.5 copies (trisomy) implied by the productive-read slope
    N["son_productive_fold_at_1p5"] = r(1.5 ** rd.loc["productive (skipping junction)", "slope"])
    N["son_productive_fold_at_0p5"] = r(0.5 ** rd.loc["productive (skipping junction)", "slope"])
    # ---------------------------------------------------------------- neighbour test
    nb = pd.read_csv(RES / "neighbour_split.tsv", sep="\t")
    for (d, s_), g in nb.groupby(["direction", "scale"]):
        key = f"nb_{d.replace(' ', '')}_{s_.replace(' ', '')}"
        w = int(g.own_wins.sum())
        N[f"{key}_wins"], N[f"{key}_n"] = w, len(g)
        N[f"{key}_frac"] = r(w / len(g))
        N[f"{key}_p"] = r(st.binomtest(w, len(g), 0.5, alternative="greater").pvalue, 2)
        N[f"{key}_cn_corr_median"] = r(g.cn_correlation.median(), 3)
        rep = g[g.t_own_only > 2]
        N[f"{key}_replicated_wins"], N[f"{key}_replicated_n"] = int(rep.own_wins.sum()), len(rep)
    for d, g in nb.drop_duplicates(["direction", "jid"]).groupby("direction"):
        key = f"nb_{d.replace(' ', '')}"
        N[f"{key}_selected"] = len(g)
        N[f"{key}_selected_genes"] = int(g.gene.nunique())
    ns = pd.read_csv(RES / "neighbour_son.tsv", sep="\t").set_index("neighbour")
    for g in ns.index:
        N[f"son_joint_{g}_t_own"] = r(ns.loc[g, "t_own"])
        N[f"son_joint_{g}_t_nb"] = r(ns.loc[g, "t_neighbour"])
        N[f"son_joint_{g}_distance_mb"] = r(ns.loc[g, "distance_mb"], 3)
        N[f"son_joint_{g}_cn_corr"] = r(ns.loc[g, "cn_correlation"], 3)
    N["son_joint_t_own_min"] = r(ns.t_own.min())
    N["son_joint_t_own_max"] = r(ns.t_own.max())
    # ---------------------------------------------------------------- trisomy 21
    C = pd.read_csv(RES / "t21_cohorts.tsv", sep="\t")
    N["t21_cohorts"] = len(C)
    N["t21_cohorts_up"] = int((C.son_dlogit > 0).sum())
    N["t21_units_t21"] = int(C.n_t21.sum())
    N["t21_units_d21"] = int(C.n_d21.sum())
    N["t21_dlogit_min"] = r(C.son_dlogit.min())
    N["t21_dlogit_max"] = r(C.son_dlogit.max())
    N["t21_cohort"] = {row.cohort: dict(share_d21=r(row.son_share_d21, 4), share_t21=r(row.son_share_t21, 4),
                                        dlogit=r(row.son_dlogit, 4), p=r(row.son_p, 3), n_t21=int(row.n_t21),
                                        n_d21=int(row.n_d21), exit_reads=int(row.son_exit_reads),
                                        ctrl_median=r(row.resp_other_median, 3),
                                        son_percentile=r(row.son_percentile_vs_resp_other, 4),
                                        chr21_dose_log2=r(row.chr21_dose_log2, 3))
                       for row in C.itertuples()}
    N["t21_chr21_dose_log2_median"] = r(C.chr21_dose_log2.median(), 3)
    N["t21_chr21_dose_log2_min"] = r(C.chr21_dose_log2.min(), 3)
    N["t21_chr21_dose_log2_max"] = r(C.chr21_dose_log2.max(), 3)
    N["t21_cohorts_untested"] = int(C.son_se.isna().sum())
    N["t21_son_percentile_min"] = r(C.son_percentile_vs_resp_other.min(), 4)
    M = kv("t21_meta.tsv")
    for k in ("groups", "groups_positive", "groups_tested", "groups_p_lt_0.05_positive", "re_groups"):
        N[f"t21_{k.replace('.', '')}"] = int(float(M[k]))
    for k in ("re_dlogit", "re_se", "re_ci_lo", "re_ci_hi", "re_i2", "sign_test_p_groups"):
        N[f"t21_{k}"] = r(M[k])
    N["t21_re_p"] = r(M["re_p"], 2)
    N["t21_re_share_ratio_note"] = "re_dlogit is a pooled logit shift"
    for k in ("resp_other", "resp_chr21", "nse_chr21", "nse_other", "ctrl_other"):
        N[f"t21_{k}_median"] = r(M[f"{k}_median_of_cohort_medians"], 3)
        N[f"t21_{k}_cohorts_up"] = int(float(M[f"{k}_cohorts_positive"]))
    N["son_ccle_pred_dlogit_trisomy"] = r(float(a.beta) * np.log2(1.5))
    # ---------------------------------------------------------------- controls: aneuploidy, NMD, knockdown
    S = pd.read_csv(RES / "son_controls.tsv", sep="\t").set_index("comparison")
    tags = {"RPE1 trisomy 21": "rpe1_t21", "RPE1 trisomy 5 and 12": "rpe1_t5t12", "HCT116 tetrasomy 5": "hct_t5",
            "HCT116 trisomy 8": "hct_t8", "HeLa SMG6+SMG7 knockdown": "hela_dkd", "HeLa UPF1 knockdown": "hela_upf1",
            "H9 stem cells, UPF1 knockdown": "hesc_upf1", "H1 stem cells, SON knockdown": "hesc_sonkd"}
    for k, t in tags.items():
        x = S.loc[k]
        N.update({f"{t}_share_ref": r(x.share_ref, 4), f"{t}_share_test": r(x.share_test, 4),
                  f"{t}_dlogit": r(x.dlogit, 4), f"{t}_p": r(x.p, 3), f"{t}_exit_reads": int(x.exit_reads),
                  f"{t}_ceiling": r(x.ceiling_test, 4), f"{t}_skip_ref": r(x.skip_share_ref, 4),
                  f"{t}_skip_test": r(x.skip_share_test, 4)})
    non21 = S.loc[["RPE1 trisomy 5 and 12", "HCT116 tetrasomy 5", "HCT116 trisomy 8"]]
    N["non21_aneuploidy_mean_dlogit"] = r(non21.dlogit.mean(), 4)
    # ---------------------------------------------------------------- blastocysts
    B = pd.read_csv(RES / "blastocyst_classes.tsv", sep="\t").set_index("cls")
    for k in B.index:
        for col in ("junctions", "gain_logor", "gain_null_median", "gain_p_upper", "gain_strata", "loss_logor",
                    "loss_null_median", "loss_p_lower", "loss_strata"):
            N[f"blast_{k}_{col}"] = r(B.loc[k, col], 4)
    md = pd.read_csv(RES / "blastocyst_son.tsv", sep="\t")
    N["blast_embryos"] = int(md.embryos.sum())
    # ---------------------------------------------------------------- TCGA
    T = pd.read_csv(RES / "tcga_targets.tsv", sep="\t").set_index("target")
    s = T.loc["SON_exit"]
    N.update(tcga_son_n=int(s.n_tumours), tcga_son_types=int(s.n_types), tcga_son_beta=r(s.beta), tcga_son_t=r(s.t),
             tcga_son_null_p99=r(s.null_p99), tcga_son_null_n=int(s.null_n), tcga_son_t_without_purity=r(s.t_without_purity),
             tcga_son_pooled_share=r(s.pooled_share, 4))
    N["tcga_arm_called_n"] = int(sum(s[f"arm_{lab}_n"] for lab in ("gain", "neutral", "loss")))
    for lab in ("gain", "neutral", "loss"):
        N[f"tcga_arm_{lab}_n"] = int(s[f"arm_{lab}_n"])
        N[f"tcga_arm_{lab}_share"] = r(s[f"arm_{lab}_share"], 4)
    for lab in ("gain", "loss"):
        N[f"tcga_arm_{lab}_dlogit"] = r(s[f"arm_{lab}_dlogit"], 4)
        N[f"tcga_arm_{lab}_t"] = r(s[f"arm_{lab}_t"], 4)
    ctl = T.drop(index="SON_exit")
    N["tcga_controls_tested"] = len(ctl)
    N["tcga_controls_pass"] = int(ctl.passes.astype(str).eq("True").sum())
    ccle_pass = set(sr[sr["pass"]].gene)
    cp = ctl[ctl.gene.isin(ccle_pass)]
    N["tcga_ccle_passing_controls_tested"] = len(cp)
    N["tcga_ccle_passing_controls_pass"] = int(cp.passes.astype(str).eq("True").sum())
    cf = ctl[~ctl.gene.isin(ccle_pass)]
    N["tcga_ccle_failing_controls_tested"] = len(cf)
    N["tcga_ccle_failing_controls_pass"] = int(cf.passes.astype(str).eq("True").sum())
    N["tcga_control_t"] = {g: r(t, 4) for g, t in zip(ctl.gene, ctl.t)}
    N["tcga_n_tumours_min"] = int(T.n_tumours.min())
    N["tcga_n_tumours_max"] = int(T.n_tumours.max())
    # ---------------------------------------------------------------- GTEx
    G = pd.read_csv(RES / "gtex_son_tissues.tsv", sep="\t")
    cns, other = G[G.cns], G[~G.cns & ~G.cultured]
    N.update(gtex_cns_n=len(cns), gtex_cns_share_min=r(cns.share.min(), 4), gtex_cns_share_max=r(cns.share.max(), 4),
             gtex_cns_gain_min=r(cns.min_gain.min(), 4), gtex_cns_gain_max=r(cns.min_gain.max(), 4),
             gtex_other_n=len(other), gtex_other_share_min=r(other.share.min(), 4),
             gtex_other_share_max=r(other.share.max(), 4), gtex_other_share_median=r(other.share.median(), 4),
             gtex_samples=int(G.samples.sum()), gtex_samples_tissue=int(G[~G.cultured].samples.sum()))
    out = HERE / "numbers.json"
    with open(out, "w") as fh:
        json.dump(N, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print(f"wrote {out} ({len(N)} keys)")


if __name__ == "__main__":
    main()
