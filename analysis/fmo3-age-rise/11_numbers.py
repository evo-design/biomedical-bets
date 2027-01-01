"""Collect every number shown on the page into numbers.json (values computed from results/)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        x = float(x)
        if not np.isfinite(x):
            return None  # undefined values (for example an HC3 interval at leverage 1) are written as null
        return int(x) if x.is_integer() and abs(x) < 1e15 else float(f"{x:.8g}")
    return x


out = {}
T = pd.read_csv(R / "gtex_tissues.tsv", sep="\t")
neg = T[T.slope <= 0]
out["gtex"] = {
    "tissues": len(T), "positive": int((T.slope > 0).sum()), "negative": int((T.slope <= 0).sum()),
    "negative_tissues": {r.tissue: r.slope for r in neg.itertuples()},
    "q05_ols": int((T.q < 0.05).sum()), "q05_hc3": int((T.q_hc3 < 0.05).sum()),
    "p05_hc3": int((T.p_hc3 < 0.05).sum()),
    "median_slope": float(T.slope.median()),
    "extrahepatic_median_tpm_min": float(T[T.tissue != "Liver"].median_tpm.min()),
    "extrahepatic_median_tpm_max": float(T[T.tissue != "Liver"].median_tpm.max()),
    "donors_min": int(T.n.min()), "donors_max": int(T.n.max()),
    "by_tissue": {r.tissue: {"n": r.n, "median_tpm": r.median_tpm, "slope": r.slope, "p": r.p, "q": r.q,
                             "p_hc3": r.p_hc3, "q_hc3": r.q_hc3, "lo_hc3": r.lo_hc3, "hi_hc3": r.hi_hc3,
                             "rank_by_slope": i + 1}
                  for i, r in enumerate(T.itertuples())},
}
S = pd.read_csv(R / "gtex_rank_summary.tsv", sep="\t", index_col=0)["value"]
rk = pd.read_csv(R / "gtex_rank.tsv", sep="\t")
out["rank"] = {k: S[k] for k in S.index}
out["rank"]["genes_above_fmo3"] = int(S["fmo3_rank_expressed"]) - 1
out["rank"]["top_percent"] = 100 * S["fmo3_rank_expressed"] / S["genes_ranked"]
out["rank"]["top_genes"] = rk.head(15).symbol.tolist()
out["rank"]["rank_of"] = {r.symbol: r.rank_expressed for r in rk.head(15).itertuples()}
out["rank"]["mean_t_median_all_genes"] = float(rk.mean_t_expressed.median())
out["rank"]["genes_mean_t_above_2"] = int((rk.mean_t_expressed > 2).sum())
pa = pd.read_csv(R / "gtex_pancreas_age.tsv", sep="\t", index_col=0)
out["pancreas_brackets"] = {b: {"donors": r["count"], "mean_log2": r["mean"], "median_log2": r["median"],
                                "median_tpm": 2 ** r["median"] - 1} for b, r in pa.iterrows()}

L = pd.read_csv(R / "lcm_islets.tsv", sep="\t")
tests = pd.read_csv(R / "islet_age_tests.tsv", sep="\t").set_index("test")
out["islet_tests"] = {t: {k: r[k] for k in ["n", "age_min", "age_max", "rho", "p"]} for t, r in tests.iterrows()}
out["lcm"] = {"donors": len(L), "under_18": int((L.age < 18).sum()), "adults": int((L.age >= 18).sum()),
              "age_min": L.age.min(), "age_max": L.age.max(), "zero_values": int((L.FMO3 == 0).sum())}
D = pd.read_csv(R / "islet48_donors.tsv", sep="\t")
out["islet48"] = {"donors": len(D), "age_min": D.age.min(), "age_max": D.age.max(),
                  "stellate_cells_min": int(D.n_stellate.min()), "stellate_cells_median": float(D.n_stellate.median()),
                  "stellate_cpm_median": float(D.stellate_cpm.median()), "islet_cpm_median": float(D.islet_cpm.median()),
                  "disease": D.disease.value_counts().to_dict()}

sh = pd.read_csv(R / "islet48_share.tsv", sep="\t", index_col=0)["fmo3_share"]
out["islet48"]["stellate_share_pct"] = 100 * sh["pancreatic stellate cell"]

# brain and the rest
brain = T.tissue.str.startswith("Brain")
out["gtex"]["brain"] = {"tissues": int(brain.sum()), "positive": int((T.slope[brain] > 0).sum()),
                        "q05_ols": int((T.q[brain] < 0.05).sum()), "q05_hc3": int((T.q_hc3[brain] < 0.05).sum()),
                        "median_slope": float(T.slope[brain].median()),
                        "passing": T.tissue[brain & (T.q < 0.05)].tolist()}
out["gtex"]["outside_brain"] = {"tissues": int((~brain).sum()), "positive": int((T.slope[~brain] > 0).sum()),
                                "q05_ols": int((T.q[~brain] < 0.05).sum()), "q05_hc3": int((T.q_hc3[~brain] < 0.05).sum()),
                                "median_slope": float(T.slope[~brain].median())}

# other flavin monooxygenase genes
from scipy.stats import spearmanr  # noqa: E402
Fm = pd.read_csv(R / "gtex_fmo_family.tsv", sep="\t")
out["family"] = {}
for g, d in Fm.groupby("gene"):
    r = spearmanr(d.slope, d.fmo3_slope)
    out["family"][g] = {"positive": int((d.slope > 0).sum()), "q05": int((d.q < 0.05).sum()),
                        "median_tpm": float(d.median_tpm.median()), "rho_with_fmo3_slopes": r.statistic,
                        "p_rho": r.pvalue,
                        "rank": int(rk.loc[rk.symbol == g, "rank_expressed"].iloc[0]) if g in set(rk.symbol) else None}

# broad makeup adjustment
Mk = pd.read_csv(R / "gtex_makeup.tsv", sep="\t")
sig = Mk[Mk.q < 0.05]
out["makeup"] = {"tissues": len(sig), "median_ratio": float((sig.slope_adj / sig.slope).median()),
                 "median_ratio_pct": 100 * float((sig.slope_adj / sig.slope).median()),
                 "still_positive_p05": int(((sig.slope_adj > 0) & (sig.p_adj < 0.05)).sum()),
                 "panels_min": int(Mk.panels.min()), "panels_max": int(Mk.panels.max())}
Bs = pd.read_csv(R / "gtex_breast_sex.tsv", sep="\t").set_index("sex")
out["breast_by_sex"] = {k: {c: Bs.loc[k, c] for c in Bs.columns} for k in Bs.index}

# protein
Cm = pd.read_csv(R / "cptac_fmo3_models.tsv", sep="\t")
out["cptac"] = {f"{r.model}_{r.cohort}": {"n": r.n, "rho": r.rho, "lo": r.lo, "hi": r.hi, "p": r.p} for r in Cm.itertuples()}
Cs = pd.read_csv(R / "cptac_rank_summary.tsv", sep="\t", index_col=0)["value"]
out["cptac"]["rank"] = {k: Cs[k] for k in Cs.index}
pts = pd.read_csv(R / "cptac_fmo3_age.tsv", sep="\t")
out["cptac"]["age_min"], out["cptac"]["age_max"] = pts.age.min(), pts.age.max()
Dd = pd.read_csv(R / "ding_adrenal.tsv", sep="\t").iloc[0]
out["ding"] = {k: Dd[k] for k in ["n", "age_min", "age_max", "under_18", "rho", "p", "rank_by_p"]}
out["ding"]["adults_18"] = int(Dd.n - Dd.under_18)
out["ding"]["tissues_listing_fmo3"] = Dd.tissues_listing_fmo3.split(";")   # tissues where FMO3 is listed as rising
out["ding"]["tissues_fmo3_not_up"] = int(Dd.tissues_fmo3_not_up)
Db = pd.read_csv(R / "ding_bounds.tsv", sep="\t")
out["ding"]["bounds"] = {str(int(r.cutoff)): {"kept": r.kept, "excluded": r.excluded, "min_rho": r.min_rho}
                         for r in Db.itertuples()}

# breast atlas
Hs = pd.read_csv(R / "hbca_summary.tsv", sep="\t", index_col=0)["value"]
out["hbca"] = {k: Hs[k] for k in Hs.index}
for k in ["pm_share_young_median", "pm_share_old_median", "pm_share_pre_median", "pm_share_post_median",
          "fib_frac_young_median", "fib_frac_old_median"]:
    out["hbca"][k + "_pct"] = 100 * Hs[k]

# TGF-beta
Tg = pd.read_csv(R / "tgfb_comparisons.tsv", sep="\t")
Tc = Tg[Tg.kind != "medium"]
w = Tc.pivot_table(index=["dataset", "comparison"], columns="gene", values="log2fc")
g3 = Tc[(Tc.dataset == "GSE273882")].pivot_table(index="comparison", columns="gene", values="ratio")
sep = Tc[(Tc.dataset == "GSE273882") & (Tc.gene == "FMO3")].separated
out["tgfb"] = {"datasets": int(Tc.dataset.nunique()), "comparisons": int(w.FMO3.notna().sum()),
               "fmo3_down": int((w.FMO3 < 0).sum()), "fmo2_down": int((w.FMO2 < 0).sum()),
               "fmo3_down_gt20pct": int((w.FMO3 < np.log2(0.8)).sum()),
               "fmo2_comparisons": int(w.FMO2.notna().sum()),
               "markers_up": int(((w.ACTA2 > 0) & (w.SERPINE1 > 0)).sum()),
               "fmo3_median_ratio": float(2 ** w.FMO3.median()), "fmo2_median_ratio": float(2 ** w.FMO2.median()),
               "fmo2_below_fmo3": int((w.FMO2 < w.FMO3).sum()),
               "gse273882": {"lines": len(g3), "fmo3_ratio_min": g3.FMO3.min(), "fmo3_ratio_max": g3.FMO3.max(),
                             "fmo2_ratio_min": g3.FMO2.min(), "fmo2_ratio_max": g3.FMO2.max(),
                             "acta2_fold_min": g3.ACTA2.min(), "acta2_fold_max": g3.ACTA2.max(),
                             "serpine1_fold_min": g3.SERPINE1.min(), "serpine1_fold_max": g3.SERPINE1.max(),
                             "every_library_below": int(sep.sum())},
               "medium_pairs_fmo3_ratio": Tg[(Tg.kind == "medium") & (Tg.gene == "FMO3")].set_index("comparison")
               .ratio.to_dict(),
               "ipf_lines": int((w.reset_index().comparison.str.upper().str.contains("IPF")).sum())}

# IL-13
Il = pd.read_csv(R / "il13_summary.tsv", sep="\t", index_col=0)["value"]
out["il13"] = {k: Il[k] for k in Il.index}

# muscle
Mu = pd.read_csv(R / "muscle_gse167186.tsv", sep="\t").set_index("gene")
out["muscle"] = {g: {c: Mu.loc[g, c] for c in Mu.columns} for g in Mu.index}
Md = pd.read_csv(R / "muscle_donors.tsv", sep="\t")
older = Md[Md.group != "Young Healthy"]
out["muscle_donors"] = {
    "groups": {g: {"n": len(d), "age_min": d.age.min(), "age_max": d.age.max()} for g, d in Md.groupby("group")},
    "young": {"n": int((Md.group == "Young Healthy").sum()), "age_min": Md[Md.group == "Young Healthy"].age.min(),
              "age_max": Md[Md.group == "Young Healthy"].age.max()},
    "older": {"n": len(older), "age_min": older.age.min(), "age_max": older.age.max()}}

# exon 6
Ex = pd.read_csv(R / "exon6_summary.tsv", sep="\t", index_col=0)["value"]
out["exon6"] = {k: Ex[k] for k in Ex.index}
for k in ["lung_median", "liver_median", "lung_pooled"]:
    out["exon6"][k + "_pct"] = 100 * Ex[k]

json.dump(clean(out), open(A / "numbers.json", "w"), indent=1, sort_keys=False)
print("wrote numbers.json")
