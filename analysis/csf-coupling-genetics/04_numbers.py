"""Step 4. Collect every number shown on the page into numbers.json (values rounded where the page rounds them)."""
import json

import numpy as np
import pandas as pd

from common import COHORTS, HERE, RES


def tsv(name, **kw):
    return pd.read_csv(RES / name, sep="\t", **kw)


def r(x, k=4):
    return None if pd.isna(x) else round(float(x), k)


n = {}
am = tsv("assays_matched.tsv", dtype={"SeqId": str})
rel = tsv("proxy_relation.tsv").set_index("cohort")
cnt = tsv("counts.tsv").iloc[0]
# Farinas assay counts are written by step 01, so this step reads results/ only
n["farinas"] = dict(n_assays=int(cnt.n_farinas_assays), n_peripheral=int(cnt.n_farinas_peripheral))
if int(cnt.n_matched) != len(am):
    raise ValueError("counts.tsv and assays_matched.tsv disagree")
n["pqtl"] = dict(n_matched=len(am), n_cis_rows=int(cnt.n_farinas_with_cis), n_table29=int(cnt.n_table29),
                 n_proteins=int(am.UniProt.nunique()))
for c in COHORTS:
    x = rel.loc[c]
    n["pqtl"][c] = {k: r(x[k]) for k in rel.columns if k != "rho_p"}
rho = rel.rho
n["pqtl"]["rho_range"] = [r(rho.min(), 2), r(rho.max(), 2)]
n["pqtl"]["summed_share_range"] = [r(rel.summed_share.min(), 2), r(rel.summed_share.max(), 2)]
n["pqtl"]["summed_share_pct_range"] = [round(100 * rel.summed_share.min()), round(100 * rel.summed_share.max())]
n["pqtl"]["median_within_r_gt07_range"] = [r(rel.median_within_r_gt07.min(), 2), r(rel.median_within_r_gt07.max(), 2)]
n["pqtl"]["median_share_r_gt07_range"] = [r(rel.median_share_r_gt07.min(), 2), r(rel.median_share_r_gt07.max(), 2)]
n["pqtl"]["median_share_proxy_ge025_range"] = [r(rel.median_share_proxy_ge025.min(), 2),
                                               r(rel.median_share_proxy_ge025.max(), 2)]
n["pqtl"]["ctrl_median_share_range"] = [r(rel.ctrl_median_share.min(), 3), r(rel.ctrl_median_share.max(), 3)]
n["pqtl"]["ols_slope_range"] = [r(rel.ols_slope.min(), 2), r(rel.ols_slope.max(), 2)]
n["pqtl"]["rho_within_vs_proxy_range"] = [r(rel.rho_within_vs_proxy.min(), 2), r(rel.rho_within_vs_proxy.max(), 2)]
con = tsv("proxy_relation_concordant_rows.tsv").set_index("cohort")
n["pqtl"]["concordant_rows"] = dict(n=int(con.n.iloc[0]), rho={c: r(con.loc[c, "rho"]) for c in COHORTS},
                                    rho_range=[r(con.rho.min(), 2), r(con.rho.max(), 2)])
pb = tsv("proxy_bins.tsv")
n["pqtl"]["proxy_bins"] = [dict(lo=float(x.lo), hi=float(x.hi), n=int(x.n)) for x in pb.itertuples()]
sb = tsv("share_by_r_bin.tsv")
n["pqtl"]["share_by_stanford_r_bin"] = [dict(lo=float(x.lo), hi=float(x.hi), n=int(x.n), share=r(x.share),
                                             median_within=r(x.median_within)) for x in sb.itertuples()]

v = tsv("vtn_col6a1_share.tsv")
vd = tsv("vtn_col6a1_share_decode.tsv")
rk = tsv("vtn_col6a1_rg_rank.tsv").set_index("gene")
comp = tsv("comparator_r_gt07.tsv").set_index("cohort")
n["top_two"] = {}
for g in ["VTN", "COL6A1"]:
    a = v[v.gene == g].set_index("cohort"); b = vd[vd.gene == g].set_index("cohort")
    n["top_two"][g] = dict(variant=a.variant.iloc[0], r_csf=r(a.r_csf.iloc[0], 3), r_plasma=r(a.r_plasma.iloc[0], 3),
                           r_g=r(a.r_g.iloc[0], 3), rank_rg=int(rk.loc[g, "rank_rg"]),
                           r_obs={c: r(a.loc[c, "r_obs"], 3) for c in COHORTS},
                           share={c: r(a.loc[c, "share"], 3) for c in COHORTS},
                           share_range=[r(a.share.min(), 2), r(a.share.max(), 2)],
                           share_pct_range=[round(100 * a.share.min()), round(100 * a.share.max())],
                           within={c: r(a.loc[c, "within"], 2) for c in COHORTS},
                           within_range=[r(a.within.min(), 2), r(a.within.max(), 2)],
                           share_decode={c: r(b.loc[c, "share"], 3) for c in COHORTS},
                           share_decode_range=[r(b.share.min(), 2), r(b.share.max(), 2)],
                           r_plasma_decode=r(b.r_plasma_decode.iloc[0], 3))
allshare = pd.concat([v.share, vd.share])
n["top_two"]["share_pct_range_all"] = [round(100 * v.share.min()), round(100 * v.share.max())]
n["top_two"]["r_obs_range"] = [r(v.r_obs.min(), 3), r(v.r_obs.max(), 3)]
n["top_two"]["comparator"] = dict(n_range=[int(comp.n.min()), int(comp.n.max())],
                                  median_share_range=[r(comp.median_share.min(), 2), r(comp.median_share.max(), 2)],
                                  median_within_range=[r(comp.median_within.min(), 2), r(comp.median_within.max(), 2)])

ms = tsv("vtn_col6a1_ms.tsv").set_index("gene")
cal = tsv("ms_vs_somascan.tsv")
big = tsv("ms_big_cis.tsv")
n["ms"] = dict(n_st9=int(tsv("st9_count.tsv").n_st9.iloc[0]), n_calibration=len(cal), ratio_q95=r(cal.ratio.quantile(0.95), 1), ratio_median=r(cal.ratio.median(), 2),
               n_big=len(big), n_big_st9=int(tsv("st9_count.tsv").n_big_st9.iloc[0]), n_big_replicated=int(big.ms_replicated.sum()),
               big_not_replicated=sorted(big.loc[~big.ms_replicated, "gene"].tolist()),
               big_opposite_sign_p05=sorted(big.loc[(big["Tarkin.PROTanno.P"] < 0.05)
                                                & (np.sign(big.ms_beta) != np.sign(big.BETA)), "gene"].tolist()))
n["ms"]["big_ms_p"] = {g_: float(p_) for g_, p_ in zip(big.gene, big["Tarkin.PROTanno.P"])}
for g in ["VTN", "COL6A1"]:
    x = ms.loc[g]
    n["ms"][g] = dict(variant=x.variant, allele=x.allele, soma_beta=r(x.soma_beta, 2), var_expl=r(x.var_expl, 3),
                      ms_beta=r(x.ms_beta, 3), ms_se=r(x.ms_se, 3), ms_p=r(x.ms_p, 2), ratio=r(x.ratio, 1),
                      ratio_pct=r(x.ratio_pct, 1), ms_n=int(x.ms_n), pep_beta=r(x.pep_beta, 2), pep_se=r(x.pep_se, 3),
                      pep_p=float(x.pep_p), pep_support=int(x.pep_support), pep_n=int(x.pep_n))

cs = tsv("class_summary.tsv").iloc[0]
auc = tsv("class_auc.tsv").set_index("measure")
lg = tsv("class_logistic.tsv").set_index("term")
gc = tsv("genes_classes.tsv")
n["classes"] = dict(n_genes=int(cs.n_genes), n_unrestricted=int(cs.n_unrestricted), n_perm=int(cs.n_perm),
                    n_ret=int(cs.n_ret), n_other=int(cs.n_other), n_with_cis=int(cs.n_with_cis),
                    median_perm=r(cs.median_perm, 2), median_ret=r(cs.median_ret, 2), median_other=r(cs.median_other, 2),
                    mouse_class_sizes=dict(permeable=int(cs.mouse_perm), retained=int(cs.mouse_ret), other=int(cs.mouse_other)),
                    logistic_p_mean_r=r(lg.loc["z_mean_r", "p"], 2), logistic_p_plasma=r(lg.loc["z_plasma", "p"], 3),
                    logistic_n=int(lg.n.iloc[0]))
for m in auc.index:
    n["classes"]["auc_" + m] = dict(auc=r(auc.loc[m, "auc"], 3), lo=r(auc.loc[m, "lo"], 2), hi=r(auc.loc[m, "hi"], 2),
                                    mw_p=r(auc.loc[m, "mw_p"], 3), n_perm=int(auc.loc[m, "n_perm"]),
                                    n_ret=int(auc.loc[m, "n_ret"]))
for g in ["VTN", "COL6A1"]:
    x = gc[gc.gene == g].iloc[0]
    n["classes"][g] = dict(label=x.label, mean_r=r(x.mean_r, 3), mean_r_adj=r(x.mean_r_adj, 3), rank_r=int(x.rank_r),
                           rank_r_adj=int(x.rank_r_adj), ranks={c: int(x["rank_" + c]) for c in COHORTS})

x = gc[gc.gene == "APOA1"].iloc[0]
n["classes"]["APOA1"] = dict(label=x.label, r={c: r(x[c], 2) for c in COHORTS},
                             r_range=[r(min(x[c] for c in COHORTS), 2), r(max(x[c] for c in COHORTS), 2)])
p7 = tsv("peripheral_r_gt07.tsv")
n["peripheral"] = dict(n_r_gt07=len(p7), n_with_cis=int(p7.r_g.notna().sum()), n_share_ge05=int((p7.share >= 0.5).sum()),
                       genes_share_ge05=sorted(p7.loc[p7.share >= 0.5, "EntrezGeneSymbol"].tolist()))

with open(HERE / "numbers.json", "w") as fh:
    json.dump(n, fh, indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True)[:3000])
