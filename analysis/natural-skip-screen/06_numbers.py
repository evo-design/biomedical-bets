"""Step 06. Every number shown on the page, computed from results/ and written to numbers.json."""
import json

import pandas as pd

from common import HERE, RES, read_tsv


def pct(x, d=1):
    return round(100 * float(x), d)


def main():
    N = {}
    st = read_tsv(RES / "subtissues.tsv")
    N["gtex_subtissues"] = int(len(st))
    N["gtex_samples"] = int(st.n_samples.sum())
    N["gtex_subtissues_ge50"] = int((st.n_samples >= 50).sum())
    N["gtex_cell_line_subtissues"] = int(st.cell_line.sum())
    N["gtex_cell_line_samples"] = int(st.loc[st.cell_line, "n_samples"].sum())
    N["gtex_muscle_samples"] = int(st.loc[st.smtsd == "Muscle - Skeletal", "n_samples"].iloc[0])

    C = read_tsv(RES / "calibration.tsv").set_index("analysis")
    m = C.loc["main"]
    N["pos_n"] = int(m.pos_n)
    N["pos_robust"] = int(m.pos_k)
    N["pos_not_robust"] = int(m.pos_n - m.pos_k)
    N["pos_robust_pct"] = pct(m.pos_frac)
    N["pos_robust_ci_low_pct"] = pct(m.pos_ci_low)
    N["pos_robust_ci_high_pct"] = pct(m.pos_ci_high)
    N["bg_n"] = int(m.bg_n)
    N["bg_robust"] = int(m.bg_k)
    N["bg_robust_pct"] = pct(m.bg_frac)
    N["bg_robust_pct_int"] = round(100 * float(m.bg_frac))
    N["odds_ratio"] = round(float(m.odds_ratio), 2)
    N["p_one_sided"] = round(float(m.p_one_sided), 2)
    N["max_enrichment"] = round(float(m.max_enrichment), 1)
    short = {"detected only": "detected", "rule as worded (PSI only)": "written",
             "tissues only (no cell lines)": "tissues", "COL7A1 as first numbered (MANE 73, 80, 105)": "firstnum",
             "COL7A1 as first numbered, detected only": "firstnum_detected",
             "background with >= 10 P/LP truncating variants": "trunc10",
             "background with >= 1 P/LP truncating variant": "trunc1",
             "positives with experimental bypass evidence": "tested"}
    for a, k in short.items():
        r = C.loc[a]
        N[f"{k}_pos_k"] = int(r.pos_k)
        N[f"{k}_pos_n"] = int(r.pos_n)
        N[f"{k}_pos_pct"] = pct(r.pos_frac)
        N[f"{k}_bg_k"] = int(r.bg_k)
        N[f"{k}_bg_n"] = int(r.bg_n)
        N[f"{k}_bg_pct"] = pct(r.bg_frac)
        N[f"{k}_or"] = round(float(r.odds_ratio), 2)
        N[f"{k}_p"] = round(float(r.p_one_sided), 2)
        N[f"{k}_ci_low_pct"] = pct(r.pos_ci_low)
        N[f"{k}_ci_high_pct"] = pct(r.pos_ci_high)
    loo = C[C.index.str.startswith("leave out")]
    N["loo_min_p"] = round(float(loo.p_one_sided.min()), 2)
    N["loo_max_or"] = round(float(loo.odds_ratio.max()), 2)

    P = read_tsv(RES / "positives.tsv")
    N["pos_robust_names"] = "; ".join(f"{g} exon {e}" for g, e in P.loc[P.robust, ["gene", "lit_exon"]].values)
    N["pos_bypass_tested_n"] = int(P.bypass_tested.sum())
    N["pos_proposed_n"] = int(P.kind.str.startswith("proposed").sum())
    N["pos_isoform_switch_n"] = int((P.kind == "isoform switch").sum())
    for g, e, s, i, ps, mx in P[["gene", "lit_exon", "S_total", "I_total", "pooled_psi", "max_psi_50"]].values:
        N[f"psi_{g}_{e}_S"] = int(s)
        N[f"psi_{g}_{e}_I"] = int(round(i))
        N[f"psi_{g}_{e}_pooled_pct"] = round(100 * ps, 3)
        N[f"psi_{g}_{e}_max_pct"] = round(100 * mx, 2)

    S = read_tsv(RES / "background_summary.tsv").set_index("set")
    N["pos_powered"] = int(S.loc["positives", "powered"])
    N["pos_powered_low"] = int(S.loc["positives", "low"])
    N["bg_powered"] = int(S.loc["background", "powered"])
    N["bg_powered_low"] = int(S.loc["background", "low"])
    N["bg_powered_low_pct"] = pct(S.loc["background", "low_frac"])
    N["pos_powered_low_pct"] = pct(S.loc["positives", "low_frac"])
    N["max_psi_mwu_p"] = round(float(S.loc["positives", "mwu_max_psi_p_greater"]), 2)

    G = read_tsv(RES / "negative_set.tsv").iloc[0]
    N["neg_n"] = int(G.n_neg)
    N["neg_other_n"] = int(G.n_other)
    N["neg_ge10_pct"] = pct(G.neg_frac_ge10)
    N["other_ge10_pct"] = pct(G.other_frac_ge10)
    N["neg_mwu_p"] = float(f"{G.mwu_p_less:.1e}")
    N["neg_robust_pct"] = pct(G.neg_robust)
    N["other_robust_pct"] = pct(G.other_robust)

    K = read_tsv(RES / "clinical_exons.tsv")
    for r in K.itertuples():
        tag = f"{r.gene}_{r.exon}" + ("_first" if r.numbering == "first numbered" else "")
        N[f"clin_{tag}_S"] = int(r.S)
        N[f"clin_{tag}_I"] = int(round(r.I))
        N[f"clin_{tag}_pct"] = round(100 * r.psi, 3)
        N[f"clin_{tag}_len"] = int(r.coding_len)
    col = K[(K.gene == "COL7A1") & (K.numbering == "literature")]
    N["col7a1_lit_max_pct"] = round(100 * col.psi.max(), 3)

    D = read_tsv(RES / "dmd_test.tsv").set_index("subset")
    for sub, k in (("all internal exons", "all"), ("in-frame exons", "inframe"), ("out-of-frame exons", "outframe")):
        N[f"dmd_{k}_becker"] = int(D.loc[sub, "n_becker"])
        N[f"dmd_{k}_duchenne"] = int(D.loc[sub, "n_duchenne"])
        N[f"dmd_{k}_p"] = round(float(D.loc[sub, "mwu_p_greater"]), 2)
    # variants in one exon share that exon's skip share: number of distinct exons behind each label
    DV = read_tsv(RES / "dmd_variants.tsv")
    N["dmd_all_becker_exons"] = int(D.loc["all internal exons", "n_exons_becker"])
    N["dmd_all_duchenne_exons"] = int(DV[DV.label == "Duchenne"].exon_number.nunique())
    N["dmd_median_becker_pct"] = round(100 * float(D.loc["all internal exons", "median_becker"]), 4)
    N["dmd_median_duchenne_pct"] = round(100 * float(D.loc["all internal exons", "median_duchenne"]), 4)
    N["dmd_mean_becker_pct"] = round(100 * float(D.loc["all internal exons", "mean_becker"]), 2)
    N["dmd_mean_duchenne_pct"] = round(100 * float(D.loc["all internal exons", "mean_duchenne"]), 2)
    N["dmd_all_n_exons"] = int(D.loc["all internal exons", "n_exons"])
    N["dmd_all_exon_rho"] = round(float(D.loc["all internal exons", "exon_spearman_rho"]), 2)
    N["dmd_all_exon_p"] = round(float(D.loc["all internal exons", "exon_spearman_p_greater"]), 2)

    F = read_tsv(RES / "cftr.tsv")
    N["cftr_inframe_n"] = int(len(F))
    N["cftr_robust"] = int(F.robust.sum())
    N["cftr_robust_responsive"] = int((F.robust & F.responsive_deletion).sum())
    N["cftr_notrobust_responsive"] = int((~F.robust & F.responsive_deletion).sum())
    N["cftr_notrobust"] = int((~F.robust).sum())
    N["cftr_fisher_p"] = round(float(F.fisher_p_two_sided.iloc[0]), 2)
    N["cftr_robust_exons"] = ", ".join(str(e) for e in F.loc[F.robust, "exon_number"])
    ex10 = F[F.exon_number == 10].iloc[0]
    N["cftr_ex10_pooled_pct"] = round(100 * float(ex10.pooled_psi), 1)

    E = read_tsv(RES / "exon_counts.tsv").set_index("quantity")["value"]
    for k, v in E.items():
        N[k] = int(v)

    with open(HERE / "numbers.json", "w") as fh:
        json.dump(N, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print(f"numbers.json: {len(N)} values")


if __name__ == "__main__":
    main()
