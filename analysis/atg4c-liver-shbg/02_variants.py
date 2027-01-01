#!/usr/bin/env python3
"""Allelic series: is the ATG4C burden signal carried by many independent loss-of-function alleles?

Genebass single-variant results for AST, SHBG and ALP are joined to the LOFTEE high-confidence pLoF variants of
ATG4C seen at least 3 times. Per-variant SE = |beta| / |z| from the two-sided P. We pool by inverse-variance
weighting (treating variants as independent), then repeat without the variant with the smallest P
(leave-top-variant-out), without the two variants with the smallest P, and without the two alleles that FinnGen tests
(so that the UK Biobank evidence is separated from the replication), count variants with P < 0.05 in the claimed
direction and against it, and record the strongest variant against the claimed direction. Writes results/variants.tsv
and results/variants.json.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import GB, GENE, RES, VA_TRAITS, ivw, load_json, protein_pos

RES.mkdir(exist_ok=True)
SIGN = {"AST": -1, "SHBG": 1, "ALP": -1}
FINNGEN_ALLELES = ["1-62819215-C-CT", "1-62834058-TTG-T"]   # the two ATG4C variants in FinnGen's LoF list

vq = pd.DataFrame(load_json(GB / f"vqc_{GENE}.json"))
lof = vq[vq.lof == "HC"][["variant_id", "consequence", "hgvsp", "hgvsc"]].copy()
lof["residue"] = [protein_pos(p, c) for p, c in zip(lof.hgvsp, lof.hgvsc)]
lof["protein_change"] = lof.hgvsp.fillna("").str.split(":").str[-1]
out, tabs = {"n_hc_lof_variants_qc": int(len(lof))}, []
for key, a in VA_TRAITS.items():
    sign = SIGN[key]
    va = pd.DataFrame(load_json(GB / f"va_{GENE}_{a}.json"))
    v = lof.merge(va, on="variant_id", how="inner")
    v = v[v.Pvalue.notna() & v.BETA.notna()].copy()
    n_tested, ac_tested = len(v), float(v.AC.sum())
    v["z"] = np.sign(v.BETA) * stats.norm.isf(v.Pvalue.clip(lower=1e-300) / 2)
    v["se"] = (v.BETA / v.z).abs()
    v3 = v[(v.AC >= 3) & np.isfinite(v.se) & (v.se > 0)].sort_values(["Pvalue", "variant_id"])

    def pooled(d):
        b, se = ivw(d.BETA, d.se)
        return dict(n=int(len(d)), beta=b, z=b / se, p_one_sided=float(stats.norm.sf(sign * b / se)))

    top = v3.iloc[0]
    d = dict(analysis_id=a, n_tested=n_tested, allele_count_tested=ac_tested, n_ac3=int(len(v3)),
             all_ac3=pooled(v3), leave_top_out=pooled(v3.iloc[1:]), leave_top2_out=pooled(v3.iloc[2:]),
             without_finngen_alleles=pooled(v3[~v3.variant_id.isin(FINNGEN_ALLELES)]),
             top_variant=str(top.variant_id), top_protein_change=str(top.protein_change), top_ac=float(top.AC),
             top_share_chi2=float(top.z ** 2 / (v3.z ** 2).sum()),
             n_same_p05=int(((v3.Pvalue < 0.05) & (np.sign(v3.BETA) == sign)).sum()),
             n_opposite_p05=int(((v3.Pvalue < 0.05) & (np.sign(v3.BETA) != sign)).sum()))
    opp = v3[np.sign(v3.BETA) != sign]   # strongest variant against the claimed direction (smallest P)
    if len(opp):
        o = opp.iloc[0]
        d["strongest_opposite"] = dict(variant_id=str(o.variant_id), protein_change=str(o.protein_change),
                                       ac=float(o.AC), z=float(o.z), p=float(o.Pvalue))
    out[key] = d
    t = v[["variant_id", "consequence", "protein_change", "residue", "AC", "AF", "BETA", "se", "z", "Pvalue"]].copy()
    t.insert(0, "trait", key)
    t["ac3"] = t.AC >= 3
    tabs.append(t)
    print(f"{key}: {n_tested} tested, {len(v3)} with AC>=3; IVW z {d['all_ac3']['z']:.2f}; top {d['top_protein_change']} "
          f"(AC {d['top_ac']:.0f}, share {d['top_share_chi2']:.2f}); leave-top-out P {d['leave_top_out']['p_one_sided']:.3g}; "
          f"without FinnGen alleles P {d['without_finngen_alleles']['p_one_sided']:.3g}; same {d['n_same_p05']}, "
          f"opposite {d['n_opposite_p05']}")
pd.concat(tabs).sort_values(["trait", "residue", "variant_id"]).to_csv(RES / "variants.tsv", sep="\t", index=False,
                                                                       float_format="%.6g")
json.dump(out, open(RES / "variants.json", "w"), indent=1, sort_keys=True)
