"""Step 3: tests.

1. Wald ratios (coronary log odds per SD of Olink plasma CTSH) for every cis CTSH pQTL lead in FinnGen I9_CHD and
   Pan-UK Biobank phecode 411.4: ratio = outcome beta / Olink beta, SE = outcome SE / |Olink beta|.
2. Dose-response test. If rs7165139 acted on coronary disease only through plasma CTSH, every CTSH pQTL would give the
   same ratio. The comparison instruments are the four main CTSH signals (Olink credible sets ranked 1-4 by log Bayes
   factor, each above 1,000; the next is about 250), all with larger per-allele effects than rs7165139. For each, the
   outcome effect predicted from the rs7165139 ratio (t0 * Olink beta) is compared with the observed one:
   z = (observed - predicted) / sqrt(SE_obs^2 + (Olink beta * SE_t0)^2), which treats the Olink effects as fixed;
   z_diff_full also adds their estimation variance (delta method: Olink beta^2 * Var(t0) + t0^2 * SE_olink^2, with
   Var(t0) = SE_out0^2 / b0^2 + out0^2 * SE_b0^2 / b0^4). Fold = t0 / ratio. Fixed-effect IVW of the comparison
   ratios per cohort, and its z against t0. Sensitivity: the Pan-UK Biobank IVW with the rows left out in step 2 for
   an allele-frequency mismatch put back.
3. Allelic series in FinnGen and Pan-UK Biobank: signs of the ratios (P < 0.05) of all other cis leads present in
   each cohort, and each of them tested against the rs7165139 ratio as in item 2 (series_vs_lead.tsv).
4. Platforms: Olink against SomaScan (INTERVAL aptamer CTSH.8465.52.3) per allele at each lead with a SomaScan row.
5. Colocalization of the FinnGen CHD chromosome-15 signals with molecular QTLs (H4 >= 0.8): per gene and QTL type,
   number of studies, highest H4 and its sign; named rows (Olink CTSH pQTL, ADAMTS7 aorta and LCL eQTL, MORF4L1 eQTL,
   macrophage CTSH eQTL); posterior probability of rs7165139 in the colocalizing QTL credible sets; L2G scores.

Outputs (results/): wald.tsv, dose_response.tsv, ivw.tsv, series.tsv, series_vs_lead.tsv, platforms.tsv,
coloc_genes.tsv, coloc_named.tsv, pip_coloc_lead.tsv, l2g_signal2.tsv, gwas_signal2.tsv.
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import COLOC_LEAD, OLINK, RES, norm_p, write_tsv  # noqa: E402

SIG1 = "15_78774311_A_G"    # FinnGen CHD signal 1 (the ADAMTS7 signal)
SIG2 = "15_78849817_G_C"    # FinnGen CHD signal 2 (rs147228279), the signal shared with the CTSH pQTL
H4 = 0.8
MAIN = [1, 2, 3, 4]          # main CTSH signals by log Bayes factor

ins = pd.read_csv(RES / "instruments.tsv", sep="\t")
for c in ["fg", "pk"]:
    ins[f"{c}_wald"] = ins[f"{c}_beta"] / ins["b_olink"]
    ins[f"{c}_wald_se"] = ins[f"{c}_se"] / ins["b_olink"].abs()
    ins[f"{c}_wald_p"] = [norm_p(b / s) if pd.notna(b) else math.nan
                          for b, s in zip(ins[f"{c}_wald"], ins[f"{c}_wald_se"])]
    ins[f"{c}_wald_lo"] = ins[f"{c}_wald"] - 1.959964 * ins[f"{c}_wald_se"]
    ins[f"{c}_wald_hi"] = ins[f"{c}_wald"] + 1.959964 * ins[f"{c}_wald_se"]
write_tsv(ins, RES / "wald.tsv")
lead = ins[ins["variantId"] == COLOC_LEAD].iloc[0]
if not (lead["r2_chd_signal2"] > 0.9):
    raise RuntimeError("coloc lead not linked to FinnGen signal 2")
main = ins[ins["rank"].isin(MAIN)].copy()
if not (main["b_olink"].abs() > abs(lead["b_olink"])).all():
    raise RuntimeError("a main CTSH signal has a smaller effect than the coloc lead")
if not (main["logBayesFactor"] > 1000).all() or ins.loc[~ins["rank"].isin(MAIN), "logBayesFactor"].max() > 1000:
    raise RuntimeError("main-signal rule changed")

dr, ivw = [], []
for c, name in [("fg", "FinnGen I9_CHD"), ("pk", "Pan-UKBB phecode 411.4")]:
    t0, s0 = lead[f"{c}_wald"], lead[f"{c}_wald_se"]
    m = main[main[f"{c}_beta"].notna()]
    b0, sb0, y0, sy0 = lead["b_olink"], lead["se_olink"], lead[f"{c}_beta"], lead[f"{c}_se"]
    var_t0_full = sy0 ** 2 / b0 ** 2 + y0 ** 2 * sb0 ** 2 / b0 ** 4
    for _, r in m.iterrows():
        pred = t0 * r["b_olink"]
        z = (r[f"{c}_beta"] - pred) / math.sqrt(r[f"{c}_se"] ** 2 + (r["b_olink"] * s0) ** 2)
        z_full = (r[f"{c}_beta"] - pred) / math.sqrt(r[f"{c}_se"] ** 2 + r["b_olink"] ** 2 * var_t0_full
                                                      + t0 ** 2 * r["se_olink"] ** 2)
        dr.append({"cohort": name, "rank": int(r["rank"]), "variantId": r["variantId"], "rsid": r["rsid_1000g"],
                   "b_olink": r["b_olink"], "r2_coloc_lead": r["r2_coloc_lead"], "beta": r[f"{c}_beta"],
                   "se": r[f"{c}_se"], "p": r[f"{c}_p"], "pred_beta": pred, "wald": r[f"{c}_wald"],
                   "wald_se": r[f"{c}_wald_se"], "wald_p": r[f"{c}_wald_p"], "t0": t0, "t0_se": s0,
                   "t0_p": lead[f"{c}_wald_p"], "fold": t0 / r[f"{c}_wald"], "z_diff": z, "p_diff": norm_p(z),
                   "z_diff_full": z_full, "p_diff_full": norm_p(z_full)})
    w = 1 / m[f"{c}_wald_se"] ** 2
    est = float((w * m[f"{c}_wald"]).sum() / w.sum())
    se = float(1 / math.sqrt(w.sum()))
    q = float((w * (m[f"{c}_wald"] - est) ** 2).sum())
    z = (t0 - est) / math.hypot(s0, se)
    share = est * lead["b_olink"] / lead[f"{c}_beta"]
    ivw.append({"cohort": name, "n": len(m), "ivw": est, "ivw_se": se, "ivw_p": norm_p(est / se), "q": q,
                "q_df": len(m) - 1, "t0": t0, "t0_se": s0, "t0_p": lead[f"{c}_wald_p"], "fold": t0 / est,
                "z_diff": z, "p_diff": norm_p(z), "share_explained": share,
                "lead_beta": lead[f"{c}_beta"], "lead_se": lead[f"{c}_se"], "lead_p": lead[f"{c}_p"]})
# sensitivity: Pan-UK Biobank with the allele-frequency-mismatched rows put back
ms = main.copy()
back = ms["pk_beta"].isna() & ms["pk_beta_afdisc"].notna()
ms.loc[back, "pk_beta"] = ms.loc[back, "pk_beta_afdisc"]
ms.loc[back, "pk_se"] = ms.loc[back, "pk_se_afdisc"]
ms["pk_wald"] = ms["pk_beta"] / ms["b_olink"]
ms["pk_wald_se"] = ms["pk_se"] / ms["b_olink"].abs()
ms = ms[ms["pk_beta"].notna()]
t0, s0 = lead["pk_wald"], lead["pk_wald_se"]
w = 1 / ms["pk_wald_se"] ** 2
est = float((w * ms["pk_wald"]).sum() / w.sum())
se = float(1 / math.sqrt(w.sum()))
z = (t0 - est) / math.hypot(s0, se)
ivw.append({"cohort": "Pan-UKBB phecode 411.4, with allele-frequency-mismatched rows", "n": len(ms), "ivw": est,
            "ivw_se": se, "ivw_p": norm_p(est / se), "q": float((w * (ms["pk_wald"] - est) ** 2).sum()),
            "q_df": len(ms) - 1, "t0": t0, "t0_se": s0, "t0_p": lead["pk_wald_p"], "fold": t0 / est, "z_diff": z,
            "p_diff": norm_p(z), "share_explained": est * lead["b_olink"] / lead["pk_beta"],
            "lead_beta": lead["pk_beta"], "lead_se": lead["pk_se"], "lead_p": lead["pk_p"]})
dr, ivw = pd.DataFrame(dr), pd.DataFrame(ivw)
write_tsv(dr, RES / "dose_response.tsv")
write_tsv(ivw, RES / "ivw.tsv")

# ------------------------------------------------------------------ allelic series (FinnGen and Pan-UKBB)
ser = []
oth = ins[ins["variantId"] != COLOC_LEAD]
for c, name in [("fg", "FinnGen I9_CHD"), ("pk", "Pan-UKBB phecode 411.4")]:
    t = oth[oth[f"{c}_beta"].notna()]
    ser.append({"cohort": name, "n_leads": len(ins), "n_absent": int(ins[f"{c}_beta"].isna().sum()),
                "n_tested": len(t), "n_pos_p05": int(((t[f"{c}_wald"] > 0) & (t[f"{c}_wald_p"] < 0.05)).sum()),
                "n_neg_p05": int(((t[f"{c}_wald"] < 0) & (t[f"{c}_wald_p"] < 0.05)).sum()),
                "n_pos": int((t[f"{c}_wald"] > 0).sum()), "n_neg": int((t[f"{c}_wald"] < 0).sum())})
write_tsv(pd.DataFrame(ser), RES / "series.tsv")

# every other cis lead against the rs7165139 ratio, with the same test as for the main signals (pQTL effects fixed)
vs = []
for c, name in [("fg", "FinnGen I9_CHD"), ("pk", "Pan-UKBB phecode 411.4")]:
    t0, s0 = lead[f"{c}_wald"], lead[f"{c}_wald_se"]
    for _, r in oth[oth[f"{c}_beta"].notna()].iterrows():
        z = (r[f"{c}_beta"] - t0 * r["b_olink"]) / math.sqrt(r[f"{c}_se"] ** 2 + (r["b_olink"] * s0) ** 2)
        vs.append({"cohort": name, "rank": int(r["rank"]), "variantId": r["variantId"], "main": int(r["rank"]) in MAIN,
                   "b_olink": r["b_olink"], "wald": r[f"{c}_wald"], "wald_se": r[f"{c}_wald_se"],
                   "wald_p": r[f"{c}_wald_p"], "z_diff": z, "p_diff": norm_p(z)})
write_tsv(pd.DataFrame(vs), RES / "series_vs_lead.tsv")

# ------------------------------------------------------------------ Olink against SomaScan
pl = ins[ins["soma_beta"].notna()].copy()
pl["z_diff"] = (pl["b_olink"] - pl["soma_beta"]) / (pl["se_olink"] ** 2 + pl["soma_se"] ** 2) ** 0.5
pl["p_diff"] = [norm_p(z) for z in pl["z_diff"]]
pl["ratio"] = pl["soma_beta"] / pl["b_olink"]
write_tsv(pl[["rank", "variantId", "rsid_1000g", "b_olink", "se_olink", "soma_beta", "soma_se", "soma_p", "ratio",
              "z_diff", "p_diff", "r2_coloc_lead"]], RES / "platforms.tsv")

# ------------------------------------------------------------------ colocalization of the CHD signals
co = pd.read_csv(RES / "ot_coloc_chd.tsv", sep="\t", low_memory=False)
co = co[co["chdLead"].isin([SIG1, SIG2])]
qtl = co[(co["otherStudyType"] != "gwas") & (co["h4"] >= H4)].copy()
qtl = qtl.sort_values(["chdLead", "h4", "otherStudyId"], ascending=[True, False, True])
top = qtl.drop_duplicates(["chdLead", "symbol", "otherStudyType"])
cg = qtl.groupby(["chdLead", "symbol", "otherStudyType"]).agg(
    n_studies=("otherStudyId", "nunique"), n_neg=("betaRatioSignAverage", lambda s: int((s < 0).sum())),
    n_pos=("betaRatioSignAverage", lambda s: int((s > 0).sum()))).reset_index()
cg = cg.merge(top[["chdLead", "symbol", "otherStudyType", "h4", "betaRatioSignAverage", "otherStudyId",
                   "biosampleId", "projectId"]], on=["chdLead", "symbol", "otherStudyType"], how="left")
cg = cg.sort_values(["chdLead", "h4"], ascending=[True, False])
write_tsv(cg, RES / "coloc_genes.tsv")

s2 = co[co["chdLead"] == SIG2]
named = {
    "CTSH pQTL, plasma (Olink, UKB-PPP)": s2[s2["otherStudyId"] == OLINK],
    "ADAMTS7 eQTL, any tissue": s2[(s2["symbol"] == "ADAMTS7") & (s2["otherStudyType"] == "eqtl")],
    "ADAMTS7 eQTL, aorta (GTEx v10)": s2[(s2["symbol"] == "ADAMTS7") & (s2["otherStudyType"] == "eqtl")
                                        & s2["otherStudyId"].str.contains("_ge_artery_aorta_")],
    "MORF4L1 eQTL, any tissue": s2[(s2["symbol"] == "MORF4L1") & (s2["otherStudyType"] == "eqtl")],
    "CTSH eQTL, macrophages": s2[(s2["symbol"] == "CTSH") & (s2["otherStudyType"] == "eqtl")
                                & (s2["biosampleId"] == "CL_0000235")],
}
nm = []
for lab, d in named.items():
    if d.empty:
        raise RuntimeError(f"no colocalization row for {lab}")
    r = d.sort_values(["h4", "otherStudyId"], ascending=[False, True]).iloc[0]
    nm.append({"label": lab, "h4": r["h4"], "sign": r["betaRatioSignAverage"], "studyId": r["otherStudyId"],
               "biosampleId": r["biosampleId"], "otherLocusId": r["otherLocusId"],
               "n_h4_ge_0.8": int(d.loc[d["h4"] >= H4, "otherStudyId"].nunique())})
nm = pd.DataFrame(nm)
write_tsv(nm, RES / "coloc_named.tsv")

# GWAS traits colocalizing with signal 2 (H4 >= 0.8)
gw = s2[(s2["otherStudyType"] == "gwas") & (s2["h4"] >= H4)].copy()
gw["trait_group"] = gw["traitFromSource"].str.lower().map(
    lambda t: "pulse pressure" if "pulse pressure" in t else ("coronary or cardiovascular" if any(
        k in t for k in ["coronary", "ischaem", "ischem", "myocardial", "angina", "cardiovascular", "cabg"])
        else "other"))
write_tsv(gw[["otherStudyId", "traitFromSource", "trait_group", "h4", "betaRatioSignAverage", "pubmedId"]],
          RES / "gwas_signal2.tsv")

# posterior probability of rs7165139 in the Olink CTSH set, the FinnGen signal-2 set, and the colocalizing QTL sets
pm = pd.read_csv(RES / "ot_partner_members.tsv.gz", sep="\t")
cm = pd.read_csv(RES / "ot_chd_members.tsv.gz", sep="\t")
chd_sets = pd.read_csv(RES / "ot_chd_sets.tsv", sep="\t")
sig2_id = chd_sets.loc[chd_sets["leadVariantId"] == SIG2, "id"].item()
pp = [{"set": "Olink CTSH pQTL set", "pip": lead["pip_olink"]},
      {"set": "FinnGen CHD signal-2 set", "pip": float(cm.loc[(cm["credibleSetId"] == sig2_id)
                                                             & (cm["variantId"] == COLOC_LEAD),
                                                             "posteriorProbability"].max())}]
for lab in ["ADAMTS7 eQTL, any tissue", "MORF4L1 eQTL, any tissue"]:
    d = named[lab]
    d = d[d["h4"] >= H4]
    sub = pm[pm["credibleSetId"].isin(d["otherLocusId"]) & (pm["variantId"] == COLOC_LEAD)]
    pp.append({"set": f"{lab}: highest PIP of rs7165139 among {d['otherLocusId'].nunique()} colocalizing sets",
               "pip": float(sub["posteriorProbability"].max()) if len(sub) else 0.0})
    top_id = nm.loc[nm["label"] == lab, "otherLocusId"].item()
    sub = pm[(pm["credibleSetId"] == top_id) & (pm["variantId"] == COLOC_LEAD)]
    pp.append({"set": f"{lab}: set with the highest H4", "pip": float(sub["posteriorProbability"].max())
               if len(sub) else 0.0})
write_tsv(pd.DataFrame(pp), RES / "pip_coloc_lead.tsv")

l2g = pd.read_csv(RES / "ot_l2g_chd.tsv", sep="\t")
write_tsv(l2g[l2g["leadVariantId"] == SIG2].sort_values("score", ascending=False), RES / "l2g_signal2.tsv")

pd.set_option("display.width", 250)
print(dr.round(4).to_string())
print(ivw.round(4).to_string())
print(pd.DataFrame(ser).to_string())
print(pl[["variantId", "b_olink", "soma_beta", "z_diff"]].round(3).to_string())
print(nm.round(4).to_string())
print(pd.DataFrame(pp).round(3).to_string())
print(gw["trait_group"].value_counts())
