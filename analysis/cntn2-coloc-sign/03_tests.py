"""Step 3: tests.

1. CNTN2 x FinnGen colocalization rows with H4 >= 0.8: endpoints and Open Targets signs.
2. The two CNTN2 x I9_CVD_HARD rows: the documented sign recomputed from the shared credible-set variants
   (conditional beta when present, reported beta otherwise) and the sign from marginal (reported) betas only.
3. Wald ratios (log odds per SD of Olink CNTN2) at every cis CNTN2 lead in FinnGen I9_CVD_HARD and Pan-UK Biobank
   phecode 411, with the marginal pQTL beta: ratio = outcome beta / pQTL beta, SE = outcome SE / |pQTL beta|; the sign
   the ratio would take with the conditional pQTL beta; fixed-effect IVW and Cochran's Q over the FinnGen leads
   (approximate, because the leads are not fully independent).
4. Comparison over all FinnGen R12 x UKB-PPP colocalization rows with H4 >= 0.8: agreement of the stored sign with the
   documented recomputation and with the marginal recomputation; pairs, credible sets, and Olink assays with a
   reversed marginal sign; UKB-PPP leads whose marginal and conditional betas have opposite signs; agreement of the
   quality flag with opposite-signed betas. Open Targets lists an Olink assay that targets several genes (one assay
   ID, OID, for example the IL-12 heterodimer) once per gene, with identical data, so each assay is counted once:
   colocalization rows are collapsed when they share the assay, the FinnGen credible set, and the protein lead
   variant, and leads and variant rows when they share the assay and the variant.

Outputs (results/): coloc_cntn2_h4.tsv, cvd_pairs.tsv, wald.tsv, wald_summary.tsv, sign_summary.tsv,
sign_reversed.tsv, sign_proteins.tsv.
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import CVD, RES, norm_p, write_tsv  # noqa: E402

H4 = 0.8
Z = 1.959964

# ------------------------------------------------------------------ 1. CNTN2 x FinnGen colocalization rows
co = pd.read_csv(RES / "cntn2_coloc_finngen.tsv", sep="\t")
c8 = co[co["h4"] >= H4].copy()
write_tsv(c8[["otherStudyId", "traitFromSource", "cntn2Lead", "rank_cis", "h4", "betaRatioSignAverage",
              "numberColocalisingVariants", "otherLead"]], RES / "coloc_cntn2_h4.tsv")

# ------------------------------------------------------------------ 2. the CVD_HARD rows
sh = pd.read_csv(RES / "cntn2_cvd_shared.tsv", sep="\t")
sh["b_cvd_doc"] = sh["cvd_conditionalBeta"].where(sh["cvd_conditionalBeta"].notna(), sh["cvd_reportedBeta"])
sh["b_pqtl_doc"] = sh["pqtl_conditionalBeta"].where(sh["pqtl_conditionalBeta"].notna(), sh["pqtl_reportedBeta"])
sh["s_doc"] = np.sign(sh["b_cvd_doc"] / sh["b_pqtl_doc"])
sh["s_marg"] = np.sign(sh["cvd_reportedBeta"] / sh["pqtl_reportedBeta"])
cp = sh.groupby(["cntn2Lead", "rank_cis", "cvdLead"]).agg(
    h4=("h4", "first"), ot_sign=("betaRatioSignAverage", "first"), n_shared=("variantId", "size"),
    sign_doc=("s_doc", "mean"), sign_marg=("s_marg", "mean"),
    pqtl_rep_min=("pqtl_reportedBeta", "min"), pqtl_rep_max=("pqtl_reportedBeta", "max"),
    pqtl_cond_min=("pqtl_conditionalBeta", "min"), pqtl_cond_max=("pqtl_conditionalBeta", "max"),
    n_flagged=("pqtl_flag", "sum")).reset_index()
write_tsv(cp, RES / "cvd_pairs.tsv")

# ------------------------------------------------------------------ 3. Wald ratios at the cis leads
ins = pd.read_csv(RES / "instruments.tsv", sep="\t")
for c in ("fg", "pk"):
    ins[f"{c}_wald"] = ins[f"{c}_beta"] / ins["b_marg"]
    ins[f"{c}_wald_se"] = ins[f"{c}_se"] / ins["b_marg"].abs()
    ins[f"{c}_wald_p"] = [norm_p(b / s) if pd.notna(b) else math.nan
                          for b, s in zip(ins[f"{c}_wald"], ins[f"{c}_wald_se"])]
    ins[f"{c}_wald_lo"] = ins[f"{c}_wald"] - Z * ins[f"{c}_wald_se"]
    ins[f"{c}_wald_hi"] = ins[f"{c}_wald"] + Z * ins[f"{c}_wald_se"]
    ins[f"{c}_sign_cond"] = np.sign(ins[f"{c}_beta"] / ins["b_cond"])
write_tsv(ins, RES / "wald.tsv")
summ = []
for c, name in (("fg", "FinnGen I9_CVD_HARD"), ("pk", "Pan-UKBB phecode 411")):
    t = ins[ins[f"{c}_beta"].notna()]
    w = 1 / t[f"{c}_wald_se"] ** 2
    est = float((w * t[f"{c}_wald"]).sum() / w.sum())
    se = float(1 / math.sqrt(w.sum()))
    q = float((w * (t[f"{c}_wald"] - est) ** 2).sum())
    summ.append({"cohort": name, "n_leads": len(ins), "n_tested": len(t), "absent": ";".join(
        ins.loc[ins[f"{c}_beta"].isna(), "variantId"]),
        "n_pos_p05": int(((t[f"{c}_wald"] > 0) & (t[f"{c}_wald_p"] < 0.05)).sum()),
        "n_neg_p05": int(((t[f"{c}_wald"] < 0) & (t[f"{c}_wald_p"] < 0.05)).sum()),
        "ivw": est, "ivw_se": se, "ivw_p": norm_p(est / se), "q": q, "q_df": len(t) - 1})
write_tsv(pd.DataFrame(summ), RES / "wald_summary.tsv")

# ------------------------------------------------------------------ 4. all FinnGen x UKB-PPP pairs
OID = r"_(OID\d+)_v\d+$"
aud = pd.read_csv(RES / "sign_pairs.tsv.gz", sep="\t")
ok = aud[aud["n_shared"].notna() & (aud["n_shared"] > 0)].copy()
ok["assay"] = ok["rightStudyId"].str.extract(OID)[0]
if ok["assay"].isna().any():
    raise RuntimeError("UKB-PPP study IDs without an Olink assay ID")
genes = ok.groupby("assay")["symbol"].agg(lambda x: "/".join(sorted(set(x))))
n_rows = len(ok)
n_multi = int((ok.groupby("assay")["rightStudyId"].nunique() > 1).sum())
ok = ok.sort_values(["assay", "leftLocusId", "rightLead", "rightStudyId"])
dup = ok.duplicated(["assay", "leftLocusId", "rightLead"])
for col in ("h4", "sign_doc", "sign_marg", "n_shared"):
    same = ok.groupby(["assay", "leftLocusId", "rightLead"])[col].nunique() == 1
    if not same.all():
        raise RuntimeError(f"rows of one assay, FinnGen set, and lead differ in {col}")
ok = ok[~dup].copy()
ok["genes"] = ok["assay"].map(genes)
ok["ot"] = np.sign(ok["betaRatioSignAverage"].round(6))
ok["doc"] = np.sign(ok["sign_doc"].round(6))
ok["marg"] = np.sign(ok["sign_marg"].round(6))
rev = ok[(ok["sign_doc"] * ok["sign_marg"]) < 0]
leads = pd.read_csv(RES / "sign_leads.tsv.gz", sep="\t")
leads["assay"] = leads["studyId"].str.extract(OID)[0]
if leads["assay"].isna().any():
    raise RuntimeError("UKB-PPP lead rows without an Olink assay ID")
set_assay = dict(zip(leads["credibleSetId"], leads["assay"]))
leads = leads.drop_duplicates(["assay", "leadVariantId"])
lb = leads[leads["reportedBeta"].notna() & leads["conditionalBeta"].notna() & (leads["reportedBeta"] != 0)
           & (leads["conditionalBeta"] != 0)]
lflip = np.sign(lb["reportedBeta"]) != np.sign(lb["conditionalBeta"])
fl = pd.read_csv(RES / "sign_flags.tsv.gz", sep="\t", keep_default_na=False, na_values=[""])
fl["assay"] = fl["credibleSetId"].map(set_assay)
if fl["assay"].isna().any():
    raise RuntimeError("flag rows whose credible set has no lead row")
fl = fl.drop_duplicates(["assay", "leadVariantId", "variantId"]).copy()
fl["opp"] = (fl["reportedBeta"] * fl["conditionalBeta"]) < 0
fl["flag"] = fl["flag"].astype(str) == "True"
rl = fl[fl["is_lead"].astype(str).eq("True") & fl["group"].str.contains("reversed_pqtl_set")]
S = {
    "n_pairs_rows": n_rows, "n_duplicate_rows": int(dup.sum()), "n_multi_gene_assays": n_multi,
    "n_pairs": len(ok), "n_pairs_with_shared": len(ok),
    "n_ot_eq_doc_sign": int((ok["ot"] == ok["doc"]).sum()),
    "n_ot_eq_doc_exact": int((np.abs(ok["betaRatioSignAverage"] - ok["sign_doc"]) < 1e-5).sum()),
    "n_ot_eq_marg_sign": int((ok["ot"] == ok["marg"]).sum()),
    "n_reversed": len(rev), "frac_reversed": len(rev) / len(ok),
    "n_reversed_sets": int(len(rev[["assay", "rightLead"]].drop_duplicates())),
    "n_reversed_assays": int(rev["assay"].nunique()), "n_reversed_lead_variants": int(rev["rightLead"].nunique()),
    "n_assays": int(ok["assay"].nunique()), "n_pqtl_sets": int(len(ok[["assay", "rightLead"]].drop_duplicates())),
    "n_reversed_lead_opposite": int(((rev["rightLead_reportedBeta"] * rev["rightLead_conditionalBeta"]) < 0).sum()),
    "n_ukb_leads_both": len(lb), "n_ukb_leads_opposite": int(lflip.sum()), "frac_ukb_leads_opposite": float(lflip.mean()),
    "n_flag_rows": len(fl), "n_flag_true": int(fl["flag"].sum()), "n_opp_true": int(fl["opp"].sum()),
    "n_flag_eq_opp": int((fl["flag"] == fl["opp"]).sum()),
    "n_reversed_leads_flagged": int(rl["flag"].sum()), "n_reversed_leads": len(rl),
    "n_finngen_endpoints_reversed": int(rev["leftStudyId"].nunique()),
}
write_tsv(pd.DataFrame([S]), RES / "sign_summary.tsv")
write_tsv(rev.sort_values(["genes", "assay", "leftStudyId"]), RES / "sign_reversed.tsv")
pr = rev.groupby(["assay", "genes"]).agg(n_pairs=("leftLocusId", "size"),
                                         n_sets=("rightLead", "nunique")).reset_index()
lab_dup = pr["genes"].duplicated(keep=False)
pr["label"] = pr["genes"].where(~lab_dup, pr["genes"] + " (" + pr["assay"] + ")")
pr = pr.sort_values(["n_pairs", "label"], ascending=[False, True])
write_tsv(pr, RES / "sign_proteins.tsv")

pd.set_option("display.width", 250)
print(c8[["otherStudyId", "cntn2Lead", "rank_cis", "h4", "betaRatioSignAverage"]].to_string())
print(cp.to_string())
print(ins[["rank_cis", "variantId", "b_marg", "b_cond", "fg_wald", "fg_wald_p", "fg_sign_cond", "pk_wald",
           "pk_wald_p", "pk_wald_lo", "pk_wald_hi"]].round(4).to_string())
print(pd.DataFrame(summ).to_string())
for k, x in S.items():
    print(f"{k}: {x}")
print(pr.head(12).to_string())
