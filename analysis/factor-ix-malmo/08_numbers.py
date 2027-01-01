"""Step 8: collect every number shown on the page into numbers.json (reads results/ only; the conditional effect and
posterior inclusion probability of rs6048 come from results/ukbppp_f9_cs_rs6048.tsv, written by 02_assays.py)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import HERE, RES, RS6048  # noqa: E402


def r(x, d=4):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


def sig(x, k=2):
    """P value rounded to k significant digits."""
    return float(f"{float(x):.{k - 1}e}")


ae = pd.read_csv(RES / "assay_effects.tsv", sep="\t")
A = {row["cohort"]: row for _, row in ae.iterrows()}


def eff(c):
    a = A[c]
    return dict(beta=r(a["beta"]), lo=r(a["lo"]), hi=r(a["hi"]), p=sig(a["p"]) if a["p"] > 0 else 0.0,
                log10p=r(a["log10p"], 2), n=None if np.isnan(a["n"]) else int(a["n"]))


num = {}
num["olink"] = {
    "ukbppp": eff("UK Biobank (UKB-PPP)"),
    "finngen": eff("FinnGen"),
    "iceland": eff("Iceland"),
    "fhs_nhw": eff("Framingham, non-Hispanic White"),
    "whi_aa": eff("WHI, African American"),
}
olink_b = ae.loc[ae["platform"] == "Olink", "beta"]
num["olink"]["n_cohorts"] = int(len(olink_b))
num["olink"]["min_beta"] = r(olink_b.min(), 3)
num["olink"]["max_beta"] = r(olink_b.max(), 3)
num["olink"]["ukbppp"]["se"] = r(A["UK Biobank (UKB-PPP)"]["se"], 4)
cs = pd.read_csv(RES / "ukbppp_f9_cs_rs6048.tsv", sep="\t")
cs = cs[cs["variantId"] == RS6048["vid"]]
if len(cs) != 1:
    raise RuntimeError(f"UKB-PPP factor IX credible sets: {len(cs)} rows for rs6048")
num["olink"]["ukbppp"]["cond_beta"] = r(cs["conditionalBeta"].iloc[0], 3)
# rs6048 effect on UKB-PPP factor IX with rs12008759 held fixed, from the two-variant joint model in 03_vte_mr.py
# (reported marginal betas and 1000 Genomes LD; on the same scale as the marginal 0.354)
_mr = pd.read_csv(RES / "mr.tsv", sep="\t")
_jb = _mr.loc[_mr["key"].str.startswith("joint_rs6048_"), "exposure_joint_beta"]
if len(_jb) != 3 or _jb.isna().any():
    raise RuntimeError(f"joint exposure betas for rs6048: {_jb.tolist()}")
num["olink"]["ukbppp"]["joint_beta_min"] = r(_jb.min(), 2)
num["olink"]["ukbppp"]["joint_beta_max"] = r(_jb.max(), 2)
num["olink"]["ukbppp"]["pip"] = r(cs["posteriorProbability"].iloc[0], 3)
num["somascan"] = {
    "iceland_5307": eff("Iceland (aptamer 5307-12)"),
    "finngen_5307": eff("FinnGen (aptamer 5307-12)"),
    "finngen_4876": eff("FinnGen (aptamer 4876-32)"),
}
num["somascan"]["iceland_ratio_to_olink_iceland"] = r(A["Iceland (aptamer 5307-12)"]["beta"] / A["Iceland"]["beta"], 3)
neo = pd.read_csv(RES / "neo_fix_activity.tsv", sep="\t").set_index("model")
num["activity_neo"] = dict({k: v for k, v in eff("NEO (Netherlands)").items() if k != "n"},  # n is cited [11]
                           pct=r(neo.loc["adjusted", "b_pct"], 2),
                           pct_lo=r(neo.loc["adjusted", "lo_pct"], 2), pct_hi=r(neo.loc["adjusted", "hi_pct"], 2),
                           crude_sd=r(neo.loc["crude", "b_sd"]), crude_p=sig(neo.loc["crude", "p"]))

# cross-platform pQTLs
cp = pd.read_csv(RES / "cross_platform.tsv", sep="\t")
oth = cp[cp["rsid"] != "rs6048"]
num["cross_platform"] = dict(
    other_pairs=int(len(oth)), other_variants=int(oth["rsid"].nunique()),
    other_trans=int((oth["cis_trans"] == "trans").sum()),
    other_same_sign=int((np.sign(oth["olink"]) == np.sign(oth["somascan"])).sum()),
    other_max_absdiff=r((oth["olink"] - oth["somascan"]).abs().max(), 3),
    rs6048_olink_uk=r(cp.loc[cp["rsid"] == "rs6048", "olink"].iloc[0], 3),
    rs6048_somascan=r(cp.loc[cp["rsid"] == "rs6048", "somascan"].iloc[0], 3),
    gckr=dict(olink=r(cp[(cp["rsid"] == "rs1260326")]["olink"].iloc[0], 3),
              somascan=sorted(r(x, 2) for x in cp[(cp["rsid"] == "rs1260326")]["somascan"])),
    mlxipl_rs13234378=dict(olink=r(cp[cp["rsid"] == "rs13234378"]["olink"].iloc[0], 3),
                           somascan=r(cp[cp["rsid"] == "rs13234378"]["somascan"].iloc[0], 2)),
)
cis = pd.read_csv(RES / "somascan_cis.tsv", sep="\t")
c5 = cis[(cis["SeqId"] == "5307_12") & (cis["variant"] == "rs440051")].iloc[0]
c4 = cis[(cis["SeqId"] == "4876_32") & (cis["variant"] == "rs440051")].iloc[0]
num["somascan_cis"] = dict(
    rs440051_5307_beta=r(c5["beta_adj"], 2), rs440051_5307_mlog10p=r(c5["mLog10pval_adj"], 2),
    rs440051_4876_beta=r(c4["beta_adj"], 2), rs440051_4876_joint_p=sig(c4["P-value_joint_model"]),
    rs440051_4876_mlog10p=r(c4["mLog10pval_adj"], 2), rs440051_4876_p=sig(10 ** -c4["mLog10pval_adj"]),
    rs440051_5307_joint_p=sig(c5["P-value_joint_model"]),
    n_cis_rows=int(len(cis)), rs6048_in_any_ld_class=bool(cis["has_rs6048_in_LD_class"].any()),
    rs440051_ld_class_has_rs12008759=bool(cis.loc[cis["variant"] == "rs440051", "has_rs12008759_in_LD_class"].all()))
cor = pd.read_csv(RES / "olink_somascan_corr.tsv", sep="\t")
num["olink_somascan_spearman"] = sorted(r(x, 2) for x in cor["olink_nonnorm_corr"])

# VTE
vf = pd.read_csv(RES / "vte_finngen.tsv", sep="\t")
V = {(row["endpoint"], row["rsid"]): row for _, row in vf.iterrows()}


def vrow(k):
    x = V[k]
    return dict(beta=r(x["beta"]), se=r(x["se"]), p=sig(x["p"]), OR=r(x["OR"], 3), OR_lo=r(x["OR_lo"], 3),
                OR_hi=r(x["OR_hi"], 3), n_cases=int(x["n_cases"]), n_controls=int(x["n_controls"]), af=r(x["af"], 3))


num["vte_finngen"] = dict(vte_rs6048=vrow(("I9_VTE", "rs6048")), pe_rs6048=vrow(("I9_PULMEMB", "rs6048")),
                          vte_rs12008759=vrow(("I9_VTE", "rs12008759")), pe_rs12008759=vrow(("I9_PULMEMB", "rs12008759")))
pub = pd.read_csv(RES / "vte_published.tsv", sep="\t")
num["vte_published"] = dict(
    n_analyses=int(len(pub)), n_papers=int(pub["pubmedId"].nunique()),
    rows=[dict(study=row["studyId"], author=row["publicationFirstAuthor"], beta=r(row["reportedBeta"]),
               p=float(f"{row['pValueMantissa']:.0f}e{int(row['pValueExponent'])}"), cases=int(row["nCases"]))
          for _, row in pub.iterrows()],
    min_beta=r(pub["reportedBeta"].min(), 3), max_beta=r(pub["reportedBeta"].max(), 3),
    max_cases=int(pub["nCases"].max()),
    OR_min=r(np.exp(pub["reportedBeta"].min()), 3), OR_max=r(np.exp(pub["reportedBeta"].max()), 3),
    min_p=float(pub.sort_values("p").iloc[0][["pValueMantissa"]].iloc[0]) * 10.0 ** int(pub["pValueExponent"].min()))

# LD and MR
ld = pd.read_csv(RES / "ld_r.tsv", sep="\t").set_index("population")
num["ld"] = {p: dict(r=r(ld.loc[p, "r"], 3), r2=r(ld.loc[p, "r2"], 3), women=int(ld.loc[p, "women"]))
             for p in ld.index}
mr = pd.read_csv(RES / "mr.tsv", sep="\t").set_index("key")
num["mr"] = {k: dict(OR=r(mr.loc[k, "OR"], 3), lo=r(mr.loc[k, "OR_lo"], 3), hi=r(mr.loc[k, "OR_hi"], 3),
                     p=sig(mr.loc[k, "p"])) for k in mr.index}
num["mr"]["cond_range"] = [r(mr.loc[[k for k in mr.index if k.startswith("cond_")], "OR"].min(), 2),
                           r(mr.loc[[k for k in mr.index if k.startswith("cond_")], "OR"].max(), 2)]
ae_neo = A["NEO (Netherlands)"]
num["mr"]["activity_F"] = r((ae_neo["beta"] / ae_neo["se"]) ** 2, 1)
jz = pd.read_csv(RES / "joint_pqtl.tsv", sep="\t").set_index("assay")
num["conditional_z_finngen"] = {a: dict(rs6048=r(jz.loc[a, "z_joint_rs6048"], 2),
                                        rs12008759=r(jz.loc[a, "z_joint_rs12008759"], 2),
                                        p_rs6048=sig(jz.loc[a, "p_joint_rs6048"]),
                                        p_rs12008759=sig(jz.loc[a, "p_joint_rs12008759"])) for a in jz.index}
co = pd.read_csv(RES / "coloc.tsv", sep="\t")
num["coloc"] = {f"{row['pqtl']}|{row['outcome']}": dict(H4=r(row["H4"], 3), H3=r(row["H3"], 3), H2=r(row["H2"], 2),
                                                       n_variants=int(row["n_variants"])) for _, row in co.iterrows()}

# Cai et al. coding check and factor IX rows
cc = pd.read_csv(RES / "cai_coding.tsv", sep="\t")
c = cc[cc["status"] == "compared"]
num["cai_coding"] = dict(candidates=int(len(cc)), compared=int(len(c)), opposite=int((~c["sign_agree"].astype(bool)).sum()),
                         agree=int(c["sign_agree"].astype(bool).sum()))
cf = pd.read_csv(RES / "cai_f9.tsv", sep="\t")
c6 = cf[cf["rsid"] == "rs6048"].iloc[0]
num["cai_rs6048"] = dict(table_nhw=r(c6["NHW.beta"], 3), table_aa=r(c6["AA.beta"], 3),
                         combined_for_G=r(-c6["Combined.beta"], 3), combined_p=sig(c6["Combined.p.value"]),
                         eur_af=r(c6["EUR.AF (GNOMAD v3 Non-Finnish European)"], 3))

json.dump(num, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(num, indent=1, sort_keys=True)[:6000])
