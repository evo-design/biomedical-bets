"""Step 3: read the VWA1 rows of Zhu et al. 2025 (Briefings in Bioinformatics 26(6): bbaf633), Supplementary Tables
24 (Mendelian randomisation) and 25 (colocalisation), and bound the overall colocalisation probability implied by
each Table 25 row.

Table 25 prints, for each protein, the per-variant output of coloc.abf at one variant (dataset 1 = IBD, dataset 2 =
pQTL; N.df2 and pvalues.df2 match UKB-PPP), with SNP.PP.H4, the share of the H4 evidence carried by that variant.
In coloc.abf, H4 is proportional to p12 * sum_k exp(lABF1_k + lABF2_k) and H2 (pQTL only) to p2 * sum_k exp(lABF2_k).
Because sum_k exp(lABF1_k + lABF2_k) = exp(lABF1* + lABF2*) / SNP.PP.H4* and sum_k exp(lABF2_k) >= exp(lABF2*),
    PP.H4 / PP.H2 <= (p12 / p2) * exp(lABF1*) / SNP.PP.H4*,   so   PP.H4 <= B / (1 + B)  with B the right-hand side.
The bound is given for p12 = p2 (the largest p12 that coloc allows, so the most generous bound) and for the coloc
defaults (p12 = 1e-5, p2 = 1e-4). The CrossRef record is checked for a published correction or update.

Writes results/zhu2025_table25_bounds.tsv and results/zhu2025.json.
"""
import json
import math

import openpyxl
import pandas as pd

from common import API, DL, RES, write_json

NINE = ["COL5A1", "FKBP5", "IL15RA", "IL16", "ITIH5", "LAYN", "PCSK7", "VMO1", "VWA1"]   # named in the main text
wb = openpyxl.load_workbook(DL / "zhu2025" / "supplementary_table_bbaf633.xlsx", read_only=True, data_only=True)


def sheet(name):
    rows = list(wb[name].iter_rows(values_only=True))
    hdr_i = next(i for i, r in enumerate(rows) if r and r[0] in ("Exposure", "Gene annotation"))
    hdr = [h for h in rows[hdr_i] if h is not None]
    data = [r[:len(hdr)] for r in rows[hdr_i + 1:] if r and r[0] is not None]
    return rows[0][0], pd.DataFrame(data, columns=hdr)


t24_title, t24 = sheet("Supplementary Table 24")
t25_title, t25 = sheet("Supplementary Table 25")
out = {"t24_title": t24_title, "t25_title": t25_title, "t24_n_rows": int(len(t24)), "t25_n_rows": int(len(t25))}

v24 = t24[t24.Exposure.astype(str).str.startswith("VWA1_")]
if len(v24) != 1:
    raise RuntimeError(f"expected one VWA1 row in Table 24, found {len(v24)}")
r = v24.iloc[0]
out["t24_vwa1"] = dict(exposure=r.Exposure, method=r.Method, nsnp=int(r.Nsnp), beta=float(r.Beta), se=float(r.SE),
                       p=float(r.Pval), OR=float(r.OR), OR_lci=float(r.OR_lci95), OR_uci=float(r.OR_uci95),
                       ivw_q_p=float(r.IVW_Q_pval), presso_p=float(r.MR_PRESSO_Global_Pval))

for c in ["V.df1", "z.df1", "lABF.df1", "pvalues.df2", "N.df2", "z.df2", "lABF.df2", "internal.sum.lABF",
          "SNP.PP.H4"]:
    t25[c] = pd.to_numeric(t25[c].astype(str), errors="raise")
t25["sum_check"] = (t25["lABF.df1"] + t25["lABF.df2"] - t25["internal.sum.lABF"]).abs()
if t25.sum_check.max() > 1e-6:
    raise RuntimeError("internal.sum.lABF differs from lABF.df1 + lABF.df2; column reading is wrong")
for name, ratio in [("eq", 1.0), ("default", 1e-5 / 1e-4)]:
    B = ratio * t25["lABF.df1"].map(math.exp) / t25["SNP.PP.H4"]
    t25[f"bound_pp4_p12_{name}"] = B / (1 + B)
t25["named_in_text"] = t25["Gene annotation"].isin(NINE)
t25.drop(columns=["sum_check"]).to_csv(RES / "zhu2025_table25_bounds.tsv", sep="\t", index=False,
                                        float_format="%.6g")
v = t25[t25["Gene annotation"] == "VWA1"]
if len(v) != 1:
    raise RuntimeError(f"expected one VWA1 row in Table 25, found {len(v)}")
v = v.iloc[0]
out["t25_vwa1"] = dict(snp=v.SNP, z_ibd=v["z.df1"], labf_ibd=v["lABF.df1"], p_pqtl=v["pvalues.df2"],
                       n_pqtl=int(v["N.df2"]), z_pqtl=v["z.df2"], snp_pp_h4=v["SNP.PP.H4"],
                       bound_eq=v.bound_pp4_p12_eq, bound_default=v.bound_pp4_p12_default,
                       ratio_bound_eq=math.exp(v["lABF.df1"]) / v["SNP.PP.H4"])
nine = t25[t25.named_in_text]
out["t25_nine"] = {g: dict(snp=x.SNP, z_ibd=x["z.df1"], labf_ibd=x["lABF.df1"], snp_pp_h4=x["SNP.PP.H4"],
                           bound_eq=x.bound_pp4_p12_eq, bound_default=x.bound_pp4_p12_default)
                   for g, x in nine.set_index("Gene annotation").iterrows()}
out["t25_nine_n"] = int(nine["Gene annotation"].nunique())
out["t25_nine_max_abs_z_ibd"] = float(nine["z.df1"].abs().max())
out["t25_nine_z_ibd_min"] = float(nine["z.df1"].min())
out["t25_nine_z_ibd_max"] = float(nine["z.df1"].max())
out["t25_nine_max_bound_eq"] = float(nine.bound_pp4_p12_eq.max())
out["t25_nine_max_bound_default"] = float(nine.bound_pp4_p12_default.max())
out["t25_nine_n_labf_negative"] = int((nine["lABF.df1"] < 0).sum())
out["t25_min_snp_pp_h4"] = float(t25["SNP.PP.H4"].min())
out["t25_n_abs_z_ibd_below_1.96"] = int((t25["z.df1"].abs() < 1.96).sum())
out["t25_n_bound_eq_below_0.5"] = int((t25.bound_pp4_p12_eq < 0.5).sum())
print(json.dumps(out, indent=1, default=str))

# correction check (CrossRef record cached on 2026-12-25)
cr = json.loads((API / "crossref_zhu2025.json").read_text())["message"]
out["crossref"] = dict(doi=cr["DOI"], volume=cr.get("volume"), issue=cr.get("issue"),
                       article_number=cr.get("article-number"),
                       updated_by=cr.get("updated-by", []), update_to=cr.get("update-to", []),
                       relation_keys=sorted((cr.get("relation") or {}).keys()))
out["crossref_has_correction"] = bool(out["crossref"]["updated_by"] or out["crossref"]["update_to"])
write_json(out, RES / "zhu2025.json")
print("03_zhu.py done")
