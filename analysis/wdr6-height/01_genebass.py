#!/usr/bin/env python3
"""UK Biobank exomes (Genebass): WDR6 burden results and the allelic series behind them.

Outputs (results/):
  burden_rows.tsv      gene-burden rows (pLoF, missense|LC, synonymous) for the body-size traits shown on the page
  plof_variants.tsv    rare (AF < 1%) LOFTEE high-confidence pLoF variants with height and trunk fat-free mass results
  allelic_series.json  per trait: inverse-variance-weighted (IVW) effect of all pLoF variants, top-variant share of the
                       chi-square (all variants and AC >= 3), the largest single-variant share of the IVW weight,
                       leave-top-out IVW; summed allele frequency;
                       IVW of rare synonymous variants (negative control) and rare missense variants
"""
import json

import numpy as np
import pandas as pd

from common import DL, RES, MAX_AF, MIN_AC, z_from_p, ivw

RES.mkdir(exist_ok=True)
G = DL / "genebass"

TRAITS = {  # analysis id -> label
    "continuous-50-both_sexes--irnt": "Standing height",
    "continuous-20015-both_sexes--irnt": "Sitting height",
    "continuous-23129-both_sexes--irnt": "Trunk fat-free mass",
    "continuous-23130-both_sexes--irnt": "Trunk predicted mass",
    "continuous-23101-both_sexes--irnt": "Whole-body fat-free mass",
    "continuous-23121-both_sexes--irnt": "Arm fat-free mass (right)",
    "continuous-23125-both_sexes--irnt": "Arm fat-free mass (left)",
    "continuous-30770-both_sexes--irnt": "IGF-1",
    "continuous-21002-both_sexes--irnt": "Weight",
    "continuous-23100-both_sexes--irnt": "Whole-body fat mass",
    "continuous-23099-both_sexes--irnt": "Body fat percentage",
    "continuous-21001-both_sexes--irnt": "Body mass index",
}
rows = []
for bs in ("pLoF", "missense_LC", "synonymous"):
    pw = pd.DataFrame(json.load(open(G / f"phewas_{bs}.json"))["phewas"])
    pw["aid"] = (pw.trait_type + "-" + pw.phenocode.astype(str) + "-" + pw.pheno_sex + "-" + pw.coding.astype(str)
                 + "-" + pw.modifier.astype(str))
    for aid, lab in TRAITS.items():
        s = pw[pw.aid == aid]
        if len(s) != 1:
            raise RuntimeError(f"expected one {bs} row for {aid}, found {len(s)}")
        r = s.iloc[0]
        rows.append(dict(burden_set=bs, analysis=aid, trait=lab, BETA_Burden=r.BETA_Burden, P_Burden=r.Pvalue_Burden,
                         P_SKATO=r.Pvalue, total_variants=int(r.total_variants),
                         z_burden=float(z_from_p(r.BETA_Burden, r.Pvalue_Burden))))
bur = pd.DataFrame(rows).sort_values(["burden_set", "analysis"])
bur.to_csv(RES / "burden_rows.tsv", sep="\t", index=False, float_format="%.6g")

vq = pd.DataFrame(json.load(open(G / "variant_qc.json")))
out, tabs = {}, []
for name in ("height", "trunk_ffm"):
    va = pd.DataFrame(json.load(open(G / f"variants_{name}.json")))
    m = va.merge(vq[["variant_id", "rsid", "consequence", "hgvsp", "lof", "lof_flags"]], on="variant_id", how="left")
    m = m[m.Pvalue.notna() & m.BETA.notna()].copy()
    m["z"] = z_from_p(m.BETA, m.Pvalue)
    m["se"] = (m.BETA / m.z).abs()
    m["chi2"] = m.z ** 2
    hc = m[(m.lof == "HC") & (m.AF < MAX_AF)].sort_values(["Pvalue", "variant_id"]).copy()
    a3 = hc[hc.AC >= MIN_AC]
    r = {"n_hc": int(len(hc)), "n_hc_ac3": int(len(a3)), "sum_ac": float(hc.AC.sum()), "sum_af": float(hc.AF.sum())}
    r["ivw_beta"], r["ivw_se"], r["ivw_z"], r["ivw_p"] = ivw(hc.BETA, hc.se)
    for lab, sub in (("all", hc), ("ac3", a3)):
        top = sub.iloc[0]
        rest = sub.iloc[1:]
        b, s, z, p = ivw(rest.BETA, rest.se)
        r[f"top_{lab}"] = {"variant": top.variant_id, "hgvsp": top.hgvsp, "ac": float(top.AC),
                           "chi2_share": float(top.chi2 / sub.chi2.sum()),
                           "max_weight_share": float((sub.se ** -2).max() / (sub.se ** -2).sum()),
                           "max_weight_variant": sub.loc[(sub.se ** -2).idxmax(), "variant_id"],
                           "lto_n": int(len(rest)), "lto_beta": b, "lto_se": s, "lto_z": z, "lto_p": p}
    r["n_negative"] = int((hc.BETA < 0).sum())
    for cls, rx in (("synonymous", "synonymous_variant"), ("missense", "missense_variant")):
        sub = m[(m.consequence == rx) & (m.AF < MAX_AF)]
        b, s, z, p = ivw(sub.BETA, sub.se)
        r[f"{cls}_n"], r[f"{cls}_ivw_beta"], r[f"{cls}_ivw_se"], r[f"{cls}_ivw_z"] = int(len(sub)), b, s, z
    out[name] = r
    t = hc[["variant_id", "hgvsp", "consequence", "AC", "AF", "BETA", "se", "Pvalue"]].copy()
    t.columns = ["variant_id", "hgvsp", "consequence", "AC", "AF"] + [f"{c}_{name}" for c in ("beta", "se", "p")]
    tabs.append(t)
pv = tabs[0].merge(tabs[1][["variant_id", "AC", "beta_trunk_ffm", "se_trunk_ffm", "p_trunk_ffm"]].rename(
    columns={"AC": "AC_trunk_ffm"}), on="variant_id", how="outer").sort_values("variant_id")
pv.to_csv(RES / "plof_variants.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(out, open(RES / "allelic_series.json", "w"), indent=1, sort_keys=True)
print(bur[bur.burden_set == "pLoF"][["trait", "BETA_Burden", "P_Burden", "z_burden"]].to_string(index=False))
print(json.dumps(out, indent=1, sort_keys=True))
