"""Step 4: collect every number shown on the page into numbers.json (raw values plus a few derived ones)."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import COLOC_LEAD, HERE, OLINK, RES  # noqa: E402

ins = pd.read_csv(RES / "wald.tsv", sep="\t").set_index("variantId")
dr = pd.read_csv(RES / "dose_response.tsv", sep="\t")
ivw = pd.read_csv(RES / "ivw.tsv", sep="\t").set_index("cohort")
ser = pd.read_csv(RES / "series.tsv", sep="\t").set_index("cohort")
pl = pd.read_csv(RES / "platforms.tsv", sep="\t").set_index("variantId")
nm = pd.read_csv(RES / "coloc_named.tsv", sep="\t").set_index("label")
cg = pd.read_csv(RES / "coloc_genes.tsv", sep="\t")
gw = pd.read_csv(RES / "gwas_signal2.tsv", sep="\t")
pp = pd.read_csv(RES / "pip_coloc_lead.tsv", sep="\t")
l2g = pd.read_csv(RES / "l2g_signal2.tsv", sep="\t").set_index("symbol")
ld = pd.read_csv(RES / "ld_1000g_eur.tsv", sep="\t")
sets = pd.read_csv(RES / "ot_ctsh_sets.tsv", sep="\t")
annot = json.loads((RES / "locus_annotation.json").read_text())   # written by 02_lookups.py
FG, PK = "FinnGen I9_CHD", "Pan-UKBB phecode 411.4"

N = {}
lead = ins.loc[COLOC_LEAD]
ol = sets[sets["studyId"] == OLINK]
so = sets[sets["studyId"] != OLINK]
N["olink"] = {"n": int(ol["nSamples"].iloc[0]), "n_sets_chr15_cis": len(ins), "n_sets_total": len(ol),
              "coloc_lead": {"beta": lead["b_olink"], "se": lead["se_olink"], "eaf": lead["eaf_olink"],
                             "eaf_pct": 100 * lead["eaf_olink"], "pip": lead["pip_olink"],
                             "log_bf": lead["logBayesFactor"], "rank_by_bf": int(lead["rank"])},
              "main_log_bf_min": float(ins.loc[ins["rank"].isin([1, 2, 3, 4]), "logBayesFactor"].min()),
              "next_log_bf": float(ins.loc[~ins["rank"].isin([1, 2, 3, 4]), "logBayesFactor"].max())}
N["somascan"] = {"n": int(so["nSamples"].iloc[0]), "n_sets": len(so)}
gene = annot["genes_grch38"]
lead_pos = int(COLOC_LEAD.split("_")[1])
N["coloc_lead_position"] = {"in_morf4l1": gene["MORF4L1"]["start"] <= lead_pos <= gene["MORF4L1"]["end"],
                            "kb_to_ctsh": (gene["CTSH"]["start"] - lead_pos) / 1000}
N["finngen_chd"] = {"cases": annot["finngen_I9_CHD"]["num_cases"], "controls": annot["finngen_I9_CHD"]["num_controls"]}

M = {}
for v, x in ins.iterrows():
    if x["rank"] not in (1, 2, 3, 4) and v != COLOC_LEAD and x["rsid_1000g"] != "rs79123103":
        continue
    key = x["rsid_1000g"] if isinstance(x["rsid_1000g"], str) and x["rsid_1000g"] else f"rank{int(x['rank'])}"
    M[key] = {"variant": v, "rank": int(x["rank"]), "b_olink": x["b_olink"], "se_olink": x["se_olink"],
              "abs_ratio_to_coloc_lead": abs(x["b_olink"] / lead["b_olink"]), "eaf_olink": x["eaf_olink"],
              "fg_af": x["fg_af"], "pk_af": x["pk_af"], "pk_af_diff": x["pk_af_diff"],
              "pk_af_concordant": None if pd.isna(x["pk_af_concordant"]) else bool(x["pk_af_concordant"]),
              "pk_afdisc": {"beta": x["pk_beta_afdisc"], "se": x["pk_se_afdisc"], "p": x["pk_p_afdisc"]},
              "r2_coloc_lead": x["r2_coloc_lead"], "r2_chd_signal2": x["r2_chd_signal2"],
              "fg": {"beta": x["fg_beta"], "se": x["fg_se"], "p": x["fg_p"], "wald": x["fg_wald"],
                     "wald_se": x["fg_wald_se"], "wald_p": x["fg_wald_p"], "lo": x["fg_wald_lo"], "hi": x["fg_wald_hi"]},
              "pk": {"beta": x["pk_beta"], "se": x["pk_se"], "p": x["pk_p"], "wald": x["pk_wald"],
                     "wald_se": x["pk_wald_se"], "wald_p": x["pk_wald_p"], "lo": x["pk_wald_lo"], "hi": x["pk_wald_hi"]}}
    for c, name in (("fg", FG), ("pk", PK)):
        d = dr[(dr["cohort"] == name) & (dr["variantId"] == v)]
        if len(d):
            d = d.iloc[0]
            M[key][c].update({"pred_beta": d["pred_beta"], "fold": d["fold"], "z_diff": d["z_diff"],
                              "p_diff": d["p_diff"]})
N["instruments"] = M
t0 = M["rs7165139"]
t0["fg"]["or_per_sd"] = math.exp(t0["fg"]["wald"])
t0["fg"]["or_pct"] = 100 * (math.exp(t0["fg"]["wald"]) - 1)
t0["fg"]["or_per_allele_risk"] = math.exp(-t0["fg"]["beta"])
d_fg = dr[dr["cohort"] == FG]
d_pk = dr[dr["cohort"] == PK]
N["dose_response"] = {
    "fg": {"n": len(d_fg), "fold_min": d_fg["fold"].min(), "fold_max": d_fg["fold"].max(),
           "z_min": d_fg["z_diff"].abs().min(), "z_max": d_fg["z_diff"].abs().max(),
           "wald_min": d_fg["wald"].min(), "wald_max": d_fg["wald"].max(),
           "abs_ratio_min": d_fg["b_olink"].abs().min() / abs(lead["b_olink"]),
           "abs_ratio_max": d_fg["b_olink"].abs().max() / abs(lead["b_olink"]),
           "r2_max": d_fg["r2_coloc_lead"].max(),
           "z_full_min": d_fg["z_diff_full"].abs().min(), "z_full_max": d_fg["z_diff_full"].abs().max()},
    "pk": {"n": len(d_pk), "n_discordant": int((d_pk["p_diff"] < 0.05).sum()),
           "z_disc_min": d_pk.loc[d_pk["p_diff"] < 0.05, "z_diff"].abs().min(),
           "z_disc_max": d_pk.loc[d_pk["p_diff"] < 0.05, "z_diff"].abs().max()},
}
I = {}
for c, name in (("fg", FG), ("pk", PK)):
    x = ivw.loc[name]
    I[c] = {k: x[k] for k in ("n", "ivw", "ivw_se", "ivw_p", "q", "q_df", "fold", "z_diff", "p_diff",
                              "share_explained")}
    I[c]["share_pct"] = 100 * x["share_explained"]
    I[c]["lo"] = x["ivw"] - 1.959964 * x["ivw_se"]
    I[c]["hi"] = x["ivw"] + 1.959964 * x["ivw_se"]
    I[c]["or_per_sd"] = math.exp(x["ivw"])
x = ivw.loc[PK + ", with allele-frequency-mismatched rows"]
I["pk_with_af_mismatch"] = {k: x[k] for k in ("n", "ivw", "ivw_se", "ivw_p", "z_diff", "p_diff")}
I["pk_with_af_mismatch"]["lo"] = x["ivw"] - 1.959964 * x["ivw_se"]
I["pk_with_af_mismatch"]["hi"] = x["ivw"] + 1.959964 * x["ivw_se"]
N["ivw"] = I
N["series"] = {c: {k: int(ser.loc[name, k]) for k in ("n_leads", "n_absent", "n_tested", "n_pos_p05", "n_neg_p05",
                                                       "n_pos", "n_neg")}
               for c, name in (("fg", FG), ("pk", PK))}
vs = pd.read_csv(RES / "series_vs_lead.tsv", sep="\t")
N["series_vs_lead"] = {}
for c, name in (("fg", FG), ("pk", PK)):
    w = vs[(vs["cohort"] == name) & ~vs["main"].astype(bool)]
    same = (w["wald"] > 0) & (w["wald_p"] < 0.05) & (w["p_diff"] >= 0.05)   # positive and not different from rs7165139
    N["series_vs_lead"][c] = {"n_weaker_tested": len(w), "n_pos_p05_not_different": int(same.sum()),
                              "n_different": int((w["p_diff"] < 0.05).sum()),
                              "ranks_pos_p05_not_different": sorted(int(x) for x in w.loc[same, "rank"])}
P = {}
for v, x in pl.iterrows():
    key = x["rsid_1000g"]
    P[key] = {"olink": x["b_olink"], "soma": x["soma_beta"], "soma_se": x["soma_se"], "soma_p": x["soma_p"],
              "ratio": x["ratio"], "z": x["z_diff"], "abs_z": abs(x["z_diff"]), "p": x["p_diff"]}
P["n_leads"] = len(pl)
P["n_discordant"] = int((pl["p_diff"] < 0.05).sum())
P["n_discordant_other"] = int(((pl["p_diff"] < 0.05) & (pl.index != COLOC_LEAD)).sum())
N["platforms"] = P
C = {}
for lab, x in nm.iterrows():
    C[lab] = {"h4": x["h4"], "sign": x["sign"], "n_studies_h4_08": int(x["n_h4_ge_0.8"])}
s2 = cg[cg["chdLead"] == "15_78849817_G_C"]
s1 = cg[cg["chdLead"] == "15_78774311_A_G"]
C["signal2_n_genes_qtl"] = int(s2["symbol"].nunique())
C["signal1_adamts7_max_h4"] = float(s1.loc[s1["symbol"] == "ADAMTS7", "h4"].max())
C["signal1_n_genes_qtl"] = int(s1["symbol"].nunique())
C["gwas"] = {g: int((gw["trait_group"] == g).sum()) for g in gw["trait_group"].unique()}
C["gwas_pulse_max_h4"] = float(gw.loc[gw["trait_group"] == "pulse pressure", "h4"].max())
pulse = gw[gw["trait_group"] == "pulse pressure"]
if pulse["pubmedId"].isna().any():
    raise RuntimeError("pulse-pressure GWAS rows without a PubMed ID: "
                       + ", ".join(pulse.loc[pulse["pubmedId"].isna(), "otherStudyId"]))
C["gwas_pulse_n_publications"] = int(pulse["pubmedId"].nunique())
C["gwas_pulse_max_per_publication"] = int(pulse["pubmedId"].value_counts().max())
C["morf4l1_eqtl_n_neg"] = int(s2.loc[(s2["symbol"] == "MORF4L1") & (s2["otherStudyType"] == "eqtl"), "n_neg"].sum())
C["morf4l1_eqtl_n_pos"] = int(s2.loc[(s2["symbol"] == "MORF4L1") & (s2["otherStudyType"] == "eqtl"), "n_pos"].sum())
C["adamts7_eqtl_n_neg"] = int(s2.loc[(s2["symbol"] == "ADAMTS7") & (s2["otherStudyType"] == "eqtl"), "n_neg"].sum())
C["adamts7_eqtl_n_pos"] = int(s2.loc[(s2["symbol"] == "ADAMTS7") & (s2["otherStudyType"] == "eqtl"), "n_pos"].sum())
N["coloc"] = C
N["pip_rs7165139"] = {r["set"]: r["pip"] for _, r in pp.iterrows()}
N["l2g_signal2"] = {g: float(l2g.loc[g, "score"]) for g in ("MORF4L1", "ADAMTS7", "CTSH")}


def pair(a, b):
    x = ld[((ld["rsid_a"] == a) & (ld["rsid_b"] == b)) | ((ld["rsid_a"] == b) & (ld["rsid_b"] == a))]
    return float(x["r2_eur"].item())


N["n_1000g_eur"] = annot["n_1000g_eur"]
N["ld"] = {"coloc_vs_signal2": pair("rs7165139", "rs147228279"), "signal1_vs_signal2": pair("rs57708073", "rs147228279"),
           "coloc_vs_signal1": pair("rs7165139", "rs57708073"), "coloc_vs_rs3825807": pair("rs7165139", "rs3825807"),
           "coloc_vs_rs79123103": pair("rs7165139", "rs79123103")}


def clean(x):
    """Plain Python types for JSON; NaN becomes null."""
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if hasattr(x, "item"):
        x = x.item()
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


out = HERE / "numbers.json"
out.write_text(json.dumps(clean(N), indent=1, sort_keys=True, allow_nan=False) + "\n")
print(f"wrote {out}")
