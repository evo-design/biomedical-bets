#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (values from results/; display rounding in code)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES, write_json

S = json.loads((RES / "meta_summary.json").read_text())
C = pd.read_csv(RES / "cohort_table.tsv", sep="\t").set_index("cohort")
PC = pd.read_csv(RES / "penn_checks.tsv", sep="\t").set_index("check")["value"]
T = pd.read_csv(RES / "metareg.tsv", sep="\t")
U = pd.read_csv(RES / "family_universe.tsv", sep="\t").set_index("family")
CHK = pd.read_csv(RES / "control_arm_checks.tsv", sep="\t").set_index("analysis")
LOO = pd.read_csv(RES / "region_leave_one_out.tsv", sep="\t")
N = {}

# per-cohort values (d_QC with 95% CI, sizes)
N["cohort"] = {c: dict(d=round(r.d_qc, 2), d3=round(r.d_qc, 3), lo=round(r.lo, 2), hi=round(r.hi, 2), p=float(r.p_qc),
                       n_hf=int(r.n_hf), n_nf=int(r.n_nf), n=int(r.n_hf + r.n_nf), d_m2=round(r.d_m2, 2),
                       d_m2_3=round(r.d_m2, 3))
               for c, r in C.iterrows()}
N["n_cohorts"] = len(C)
N["n_other"] = int((C.role == "other").sum())
N["n_samples"] = S["n_samples"]
N["n_hf_all"] = int(C.n_hf.sum())
N["n_nf_all"] = int(C.n_nf.sum())
N["n_other_hf"] = int(C[C.role == "other"].n_hf.sum())
N["n_other_nf"] = int(C[C.role == "other"].n_nf.sum())
N["isg_genes"] = 12

# pools
P = S["pools"]
for k, v in P.items():
    N[f"pool_{k}"] = {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()}
    N[f"pool_{k}"]["d2"] = round(v["d"], 2)
N["penn_minus_other"] = S["penn_minus_other19"]
N["penn_minus_us"] = S["penn_minus_us_documented"]
po = S["penn_no_overlap"]
N["penn_no_overlap"] = dict(d=round(po["d"], 2), other19_diff=round(po["other19_diff"], 2), other19_p=po["other19_p"],
                            us_doc_diff=round(po["us_doc_diff"], 2), us_doc_p=po["us_doc_p"])
N["us_minus_europe"] = S["us_documented_minus_europe"]
N["penn_inside_PI"] = S["penn_inside_other19_PI"]
N["penn_datasets_inside_PI"] = S["penn_datasets_inside_other19_PI"]
N["other_sig_pos"] = S["other19_sig_pos"]
N["other_sig_neg"] = S["other19_sig_neg"]

# meta-regression
prim = T[T.set == "primary"].set_index("moderator")
N["metareg"] = {m: dict(k=int(r.k), R2=round(r.R2, 1), R2_int=int(round(r.R2)), KH_p=float(r.KH_p),
                        tau2_null=round(r.tau2_null, 3), I2_res=round(r.I2_res, 1),
                        **({} if pd.isna(r.perm_p) else {"perm_p": float(r.perm_p)}))
                for m, r in prim.iterrows() if m != "region_us+penn"}
reg = prim.loc["region_us"]
N["region_b"] = round(reg.b_us, 2)
N["region_b_se"] = round(reg.se_us, 2)
N["region_R2_pct"] = int(round(reg.R2))
N["region_KH_p"] = float(reg.KH_p)
N["region_perm_p"] = float(reg.perm_p)
N["region_I2_res"] = int(round(reg.I2_res))
r3 = prim.loc["region_3level"]
N["europe_b"] = round(r3.b_europe, 2)
N["europe_p"] = float(r3.p_europe)
N["asia_b"] = round(r3.b_asia, 2)
N["asia_p"] = float(r3.p_asia)
pen = prim.loc["region_us+penn"]
N["penn_indicator_b"] = round(pen.b_penn, 2)
N["penn_indicator_p"] = float(pen.p_penn)
others = prim.drop(index=["region_us", "region_3level", "region_us+penn"])
N["other_moderators_R2_max"] = round(others.R2.max(), 1)
N["other_moderators_p_min"] = float(others.KH_p.min())
N["other_moderators_p_max"] = float(others.KH_p.max())
oo = T[(T.set == "other_only") & (T.moderator == "region_us")].iloc[0]
N["region_other_only"] = dict(k=int(oo.k), R2=int(round(oo.R2)), KH_p=float(oo.KH_p), b=round(oo.b_us, 2))
dd = T[T.set == "primary_documented_sites"].iloc[0]
N["region_documented_sites"] = dict(k=int(dd.k), R2=int(round(dd.R2)), KH_p=float(dd.KH_p), b=round(dd.b_us, 2))
N["region_loo"] = dict(b_min=round(LOO.b_us.min(), 2), b_max=round(LOO.b_us.max(), 2), p_max=float(LOO.p_us.max()),
                       n_sig=int((LOO.p_us < 0.05).sum()), k=len(LOO))
lc = S["loco_region"]
N["region_loco"] = dict(n_centres=lc["n_centres"], perm_p_centre=round(lc["perm_p_centre"], 3),
                        **{c: dict(k=int(r["k"]), b=round(r["b_us"], 2), p=float(r["p_us"]), R2=int(round(r["R2"])))
                           for c, r in lc.items() if isinstance(r, dict)})
rs = S["random_sets"]
N["random_sets"] = dict(n=rs["n"], n_b_ge_isg=rs["n_b_ge_isg"], frac_b_ge_isg=rs["frac_b_ge_isg"],
                        b_median=round(rs["b_median"], 2), b_q95=round(rs["b_q95"], 2),
                        pct_p_lt_005=round(100 * rs["frac_p_lt_005"], 1), frac_explains=rs["frac_explains"],
                        tau2_null_median=round(rs["tau2_null_median"], 2), isg_tau2_null=round(rs["isg_tau2_null"], 2),
                        n_tau2_ge_isg=rs["n_tau2_ge_isg"], n_tau2_ge_isg_b_ge_isg=rs["n_tau2_ge_isg_b_ge_isg"],
                        n_R2_ge_isg_us_up=rs["n_R2_ge_isg_us_up"])

# control arms
A = S["arms"]
N["arms"] = dict(k=A["k"], rho_NF=round(A["rho_NF"], 2), p_NF=A["p_NF"], rho_HF=round(A["rho_HF"], 2), p_HF=A["p_HF"],
                 rho_NF_other=round(A["rho_NF_other"], 2), rho_HF_other=round(A["rho_HF_other"], 2),
                 validity_rho=round(A["validity_rho"], 2), gc_rho=round(A["gc_rho"], 2), gc_p=A["gc_p"],
                 split_NF=round(A["split_NF"]["mean"], 2), split_NF_lo=round(A["split_NF"]["lo"], 2),
                 split_NF_hi=round(A["split_NF"]["hi"], 2), split_HF=round(A["split_HF"]["mean"], 2),
                 sym_null_p={k: round(v, 2) for k, v in A["sym_null_p"].items()},
                 sd_NF=round(A["sd_NF"], 2), sd_HF=round(A["sd_HF"], 2),
                 NFstar_US=round(A["mean_NFstar_US_other"], 2), NFstar_Europe=round(A["mean_NFstar_Europe_other"], 2),
                 HFstar_US=round(A["mean_HFstar_US_other"], 2), HFstar_Europe=round(A["mean_HFstar_Europe_other"], 2),
                 k_US=A["k_US_other"], k_Europe=A["k_Europe_other"])
DEC = pd.read_csv(RES / "penn_decomposition.tsv", sep="\t").set_index("family")
N["penn_decomp"] = {f: dict(dNF_sd=round(r.dNF_sd, 2), dHF_sd=round(r.dHF_sd, 2), control_share=round(r.control_share, 2),
                            z_NF=round(r.z_NF, 2), z_HF=round(r.z_HF, 2), NF_rank_from_bottom=int(r.NF_rank_from_bottom),
                            HF_rank_from_top=int(r.HF_rank_from_top), n_cohorts=int(r.n_cohorts), k_other=int(r.k_other))
                    for f, r in DEC.iterrows()}
N["rank_universe"] = {f: int(U.loc[f, "universe"]) for f in U.index}

# composition
Co = S["composition"]
N["composition"] = dict(penn_M1=round(Co["penn_M1"], 3), penn_M2=round(Co["penn_M2"], 3),
                        penn_atten_pct=int(round(Co["penn_atten_pct"])), gap_M1=round(Co["gap_M1"], 2),
                        gap_M2=round(Co["gap_M2"], 2), gap_shrink_pct=int(round(Co["gap_shrink_pct"])),
                        gap_p_M2=Co["gap_p_M2"], n_imm_lower_hf=Co["n_imm_lower_hf"], n_cohorts=Co["n_cohorts"],
                        gap_p_M2_no_overlap=Co["gap_p_M2_no_overlap"], region_b_M2=round(Co["region_b_M2"], 2),
                        region_p_M2=Co["region_p_M2"], region_R2_M2=int(round(Co["region_R2_M2"])),
                        us_doc_M2=round(Co["us_doc_M2"], 2), europe_M2=round(Co["europe_M2"], 2))

# positive controls
N["positive_controls"] = S["positive_controls"]

# Penn biobank checks
N["penn_overlap"] = dict(shared_ids=int(PC["shared_ids"]), age_sex_agree=int(PC["shared_ids_age_sex_agree"]),
                         pct_of_GSE57338=int(round(100 * PC["shared_frac_of_GSE57338"])))
N["penn_prefix"] = {k.replace("_d_qc", ""): round(v, 2) for k, v in PC.items() if "prefix" in k}
N["race"] = dict(base=round(PC["GSE141910_adj_base_d_qc"], 3), race=round(PC["GSE141910_adj_race_d_qc"], 3),
                 race_age_sex=round(PC["GSE141910_adj_race_age_sex_d_qc"], 3),
                 white=round(PC["GSE141910_within_Caucasian_d_raw"], 2),
                 black=round(PC["GSE141910_within_African_American_d_raw"], 2))
write_json(N, HERE / "numbers.json")
print(json.dumps({k: N[k] for k in ("pool_penn3", "pool_other19", "region_b", "region_R2_pct", "region_KH_p",
                                    "penn_indicator_p", "arms", "composition")}, indent=1, default=float))
