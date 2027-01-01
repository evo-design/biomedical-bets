"""Step 4: tests on the Wald ratios, platform concordance, and colocalisation summaries.

- Parental lifespan: Wald ratio per APOH signal; fixed-effect inverse-variance-weighted (IVW) mean of the signals
  other than the missense lead; Cochran's Q across all signals and across the non-lead signals; z-tests of the lead against signals 2 and 3; power of
  the signal-2 instrument to detect the lifespan effect predicted by the lead's ratio, at its point estimate and at its
  lower 95% bound (two-sided alpha 0.05).
- Lead against signal 2 for every outcome (z-test of the difference of the two Wald ratios, assuming independence).
- Olink against SomaScan (Fenland) at the lead; colocalisation summaries of the lead and signal 2 with lipid traits.
- VEP consequence of every credible-set member (canonical transcript when it overlaps one).
Outputs: results/members_vep.tsv, lifespan_signals.tsv, lifespan_summary.tsv, lead_vs_signal2.tsv, platforms.tsv,
coloc_summary.tsv.
"""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import DL, LEAD, OLINK, RES, SOMA, norm_p, write_tsv  # noqa: E402

wald = pd.read_csv(RES / "wald.tsv", sep="\t")
mem = pd.read_csv(RES / "members_lifted.tsv", sep="\t")
sets = pd.read_csv(RES / "ot_sets.tsv", sep="\t")
var = pd.read_csv(RES / "ot_set_variants.tsv.gz", sep="\t")
co = pd.read_csv(RES / "ot_coloc.tsv", sep="\t", low_memory=False)

# ------------------------------------------------------------------ VEP consequences
vep = json.load(open(DL / "ensembl" / "vep_apoh_members.json"))
rows = []
for x in vep:
    c, p, r, a = x["id"].split(":")
    canon = [t for t in x.get("transcript_consequences", []) if t.get("canonical") == 1]
    apoh = [t for t in canon if t.get("gene_symbol") == "APOH"]
    t = apoh[0] if apoh else (canon[0] if canon else None)
    rows.append({"variantId": f"{c}_{p}_{r}_{a}", "most_severe": x["most_severe_consequence"],
                 "canonical_gene": t.get("gene_symbol") if t else "", "canonical_terms": ",".join(t["consequence_terms"]) if t else "",
                 "aa": t.get("amino_acids", "") if t else "", "protein_pos": t.get("protein_start", "") if t else "",
                 "rsid": ",".join(v["id"] for v in x.get("colocated_variants", []) if v["id"].startswith("rs"))})
vep = pd.DataFrame(rows)
vep["coding"] = vep["most_severe"].isin(["missense_variant", "stop_gained", "frameshift_variant", "inframe_deletion",
                                         "inframe_insertion", "start_lost", "stop_lost", "splice_donor_variant",
                                         "splice_acceptor_variant"])
missing = set(mem["variantId"]) - set(vep["variantId"])
if missing:
    raise SystemExit(f"VEP output lacks members: {sorted(missing)}")
mv = mem.merge(vep, on="variantId", how="left")
write_tsv(mv, RES / "members_vep.tsv")
coding_sets = mv[mv["coding"]].groupby("rank")["posteriorProbability"].sum()

# ------------------------------------------------------------------ parental lifespan by signal
life = wald[wald["outcome"] == "timmers"].merge(vep[["variantId", "most_severe", "aa", "protein_pos", "rsid"]],
                                                 on="variantId", how="left")
life["set_coding_pip"] = life["rank"].map(coding_sets).fillna(0.0)
dee = wald[wald["outcome"] == "deelen90"][["rank", "variantId", "wald", "wald_se", "wald_p"]].rename(
    columns={"variantId": "deelen_variant", "wald": "deelen_wald", "wald_se": "deelen_wald_se", "wald_p": "deelen_wald_p"})
life = life.merge(dee, on="rank", how="left")
write_tsv(life, RES / "lifespan_signals.tsv")

lead = life[life["rank"] == 1].iloc[0]
others = life[life["rank"] != 1]
w = 1 / others["wald_se"] ** 2
ivw = float((w * others["wald"]).sum() / w.sum())
ivw_se = float(1 / math.sqrt(w.sum()))
wa = 1 / life["wald_se"] ** 2
ivw_all = float((wa * life["wald"]).sum() / wa.sum())
q = float((wa * (life["wald"] - ivw_all) ** 2).sum())
q_df = len(life) - 1
q_other = float((w * (others["wald"] - ivw) ** 2).sum())   # heterogeneity among the non-lead signals alone
q_other_df = len(others) - 1


def diff(a, b):
    d = a["wald"] - b["wald"]
    se = math.sqrt(a["wald_se"] ** 2 + b["wald_se"] ** 2)
    return d / se, norm_p(d / se)


s2 = life[life["rank"] == 2].iloc[0]
s3 = life[life["rank"] == 3].iloc[0]
z2, p2 = diff(lead, s2)
z3, p3 = diff(lead, s3)
# signal-2 instrument: per-allele lifespan effect predicted by the lead's ratio, and power to detect it
exp_b = lead["wald"] * s2["b_exp"]
z_exp = exp_b / s2["se_out"]
power = stats.norm.sf(1.96 - abs(z_exp)) + stats.norm.cdf(-1.96 - abs(z_exp))
# the same power if the true effect were at the lower 95% bound of the lead's ratio
z_exp_lo = (lead["wald"] - 1.959964 * lead["wald_se"]) * s2["b_exp"] / s2["se_out"]
power_lo = stats.norm.sf(1.96 - abs(z_exp_lo)) + stats.norm.cdf(-1.96 - abs(z_exp_lo))
summ = pd.DataFrame([{
    "n_signals": len(life), "ranks": ",".join(str(int(r)) for r in life["rank"]),
    "ivw_other": ivw, "ivw_other_se": ivw_se, "ivw_other_p": norm_p(ivw / ivw_se), "n_other": len(others),
    "q_all": q, "q_df": q_df, "q_p": float(stats.chi2.sf(q, q_df)),
    "q_other": q_other, "q_other_df": q_other_df, "q_other_p": float(stats.chi2.sf(q_other, q_other_df)),
    "z_lead_vs_s2": z2, "p_lead_vs_s2": p2, "z_lead_vs_s3": z3, "p_lead_vs_s3": p3,
    "s2_expected_beta_per_allele": exp_b, "s2_observed_beta_per_allele": s2["b_out"], "s2_se_per_allele": s2["se_out"],
    "s2_expected_z": z_exp, "s2_power": power, "s2_expected_z_lead_lo95": z_exp_lo, "s2_power_lead_lo95": power_lo,
    "lead_per_allele_beta": lead["b_out"], "lead_per_allele_se": lead["se_out"],
}])
write_tsv(summ, RES / "lifespan_summary.tsv")
print(summ.T.to_string(), flush=True)

# ------------------------------------------------------------------ lead against signal 2, every outcome
rows = []
for o, g in wald.groupby("outcome", sort=True):
    a = g[g["rank"] == 1]
    b = g[g["rank"] == 2]
    if a.empty or b.empty:
        continue
    a, b = a.iloc[0], b.iloc[0]
    z, p = diff(a, b)
    rows.append({"outcome": o, "label": a["label"], "lead_variant": a["variantId"], "lead_wald": a["wald"],
                 "lead_se": a["wald_se"], "lead_p": a["wald_p"], "s2_variant": b["variantId"], "s2_b_exp": b["b_exp"],
                 "s2_wald": b["wald"], "s2_se": b["wald_se"], "s2_p": b["wald_p"], "z_diff": z, "p_diff": p})
lv = pd.DataFrame(rows)
write_tsv(lv, RES / "lead_vs_signal2.tsv")
print(lv[["outcome", "lead_wald", "s2_wald", "z_diff", "p_diff"]].to_string(), flush=True)

# ------------------------------------------------------------------ Olink against SomaScan at the lead
ol_set = sets[(sets["studyId"] == OLINK) & (sets["rank"] == 1)].iloc[0]
so_set = sets[sets["studyId"] == SOMA].iloc[0]
ol_v = var[(var["credibleSetId"] == ol_set["id"]) & (var["variantId"] == LEAD)].iloc[0]
so_v = var[(var["credibleSetId"] == so_set["id"]) & (var["variantId"] == LEAD)].iloc[0]
pair = co[(co["apohLocusId"] == ol_set["id"]) & (co["otherLocusId"] == so_set["id"])]
if len(pair) != 1:
    raise SystemExit(f"expected one Olink-SomaScan colocalisation row, found {len(pair)}")
pair = pair.iloc[0]
plat = pd.DataFrame([{
    "olink_beta": ol_v["reportedBeta"], "olink_se": ol_v["reportedStandardError"], "olink_eaf": ol_v["effectAlleleFrequency"],
    "olink_pip": ol_v["posteriorProbability"], "olink_n": ol_set["nSamples"],
    "olink_mlog10p": -(math.log10(ol_v["pValueMantissa"]) + ol_v["pValueExponent"]),
    "soma_beta": so_v["reportedBeta"], "soma_se": so_v["reportedStandardError"], "soma_n": so_set["nSamples"],
    "soma_mlog10p": -(math.log10(so_v["pValueMantissa"]) + so_v["pValueExponent"]),
    "soma_finemapping": so_set["fineMappingMethod"],
    "coloc_h4": pair["h4"], "coloc_h3": pair["h3"], "coloc_sign": pair["betaRatioSignAverage"],
    "coloc_method": pair["colocalisationMethod"],
    "z_platform_diff": (ol_v["reportedBeta"] - so_v["reportedBeta"]) /
    math.sqrt(ol_v["reportedStandardError"] ** 2 + so_v["reportedStandardError"] ** 2),
}])
write_tsv(plat, RES / "platforms.tsv")
print(plat.T.to_string(), flush=True)

# ------------------------------------------------------------------ colocalisation of the lead and signal 2
TRAITS = {  # label: exact traitFromSource strings
    "LDL cholesterol": ["Low density lipoprotein cholesterol levels"],
    "Apolipoprotein B": ["Apolipoprotein B levels"],
    "Total cholesterol": ["Total cholesterol levels"],
    "Triglycerides": ["Triglyceride levels", "Serum total triglyceride levels"],
    "Lipoprotein(a)": ["Lipoprotein (a) levels", "Lipoprotein A levels (UKB data field 30790)"],
    "Atrial fibrillation": ["Atrial fibrillation", "Atrial fibrillation and flutter"],
}
ol = co[co["apohStudyId"] == OLINK]
rows = []
for rank in (1, 2):
    g = ol[ol["apohRank"] == rank]
    rows.append({"rank": rank, "trait": "any", "n_rows": len(g), "n_h4_08": int((g["h4"] >= 0.8).sum()),
                 "max_h4": g["h4"].max(), "sign_at_max": np.nan, "n_studies_h4_08": g.loc[g["h4"] >= 0.8, "otherStudyId"].nunique()})
    for lab, names in TRAITS.items():
        x = g[g["traitFromSource"].isin(names)]
        top = x.sort_values(["h4", "otherStudyId"], ascending=[False, True]).head(1)
        rows.append({"rank": rank, "trait": lab, "n_rows": len(x), "n_h4_08": int((x["h4"] >= 0.8).sum()),
                     "max_h4": float(top["h4"].iloc[0]) if len(top) else np.nan,
                     "sign_at_max": float(top["betaRatioSignAverage"].iloc[0]) if len(top) else np.nan,
                     "n_studies_h4_08": x.loc[x["h4"] >= 0.8, "otherStudyId"].nunique()})
cs_ = pd.DataFrame(rows)
write_tsv(cs_, RES / "coloc_summary.tsv")
print(cs_.to_string(), flush=True)
