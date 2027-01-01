#!/usr/bin/env python3
"""Per-variant view of the R3HDM4 truncating-variant signal in UK Biobank exomes (Genebass single-variant results).

Variants: R3HDM4 variants that Genebass annotates as high-confidence loss of function (LOFTEE 'HC') and that have a
single-variant result for the trait. Genebass serves BETA (per allele, in SD of the inverse-normal transformed trait)
and P but no SE, so SE = |BETA / z| with z from the two-sided P. Pooled effects are inverse-variance weighted (IVW).
Subsets: all variants; variants seen once (AC 1, which could include somatic or artefactual calls); variants seen at
least twice and at least three times; and leave-top-out (drop the variant with the smallest P from the set).
Also the summed allele count and the cumulative allele frequency of the HC variants (sum AC / 2N, N = 394,841 exomes).
Writes results/variants.tsv, results/variant_pools.tsv, results/numbers_02.json.
"""
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import GENES, VA_TRAITS, N_EXOMES, RES, load, ivw

ens = GENES["R3HDM4"]
vq = pd.DataFrame(load("gb_vqc_R3HDM4.json"))
hc = vq[vq.lof == "HC"][["variant_id", "consequence", "hgvsp", "hgvsc"]]
if hc.variant_id.duplicated().any():
    raise RuntimeError("duplicated variant ids in Genebass variant QC")


def protein_pos(hgvsp, hgvsc):
    m = re.search(r"p\.[A-Za-z]{3}(\d+)", str(hgvsp))
    if m:
        return int(m.group(1))
    m = re.search(r"c\.(\d+)", str(hgvsc))   # splice variants: codon of the flanking coding base
    if m:
        return (int(m.group(1)) + 2) // 3
    raise RuntimeError(f"no protein position for {hgvsp} / {hgvsc}")


V, P, num = [], [], {}
for field, trait in VA_TRAITS.items():
    va = pd.DataFrame(load(f"gb_va_R3HDM4_continuous-{field}-both_sexes--irnt.json"))
    m = va.merge(hc, on="variant_id", how="inner")
    m = m[m.Pvalue.notna() & m.BETA.notna()].copy()
    m["z"] = np.sign(m.BETA) * norm.isf(m.Pvalue / 2)
    m = m[m.z != 0].copy()
    m["SE"] = np.abs(m.BETA / m.z)
    m["AC_int"] = m.AC.round().astype(int)
    m["protein_pos"] = [protein_pos(a, b) for a, b in zip(m.hgvsp, m.hgvsc)]
    m["trait"] = trait
    if len(m) == 0:
        raise RuntimeError(f"no HC pLoF variants with results for {trait}")
    V.append(m)
    top = m.sort_values("Pvalue").iloc[0].variant_id
    m3 = m[m.AC_int >= 3]
    top3 = m3.sort_values("Pvalue").iloc[0].variant_id
    subsets = {"all": m, "ac1": m[m.AC_int == 1], "ac2plus": m[m.AC_int >= 2], "ac3plus": m3,
               "all_minus_top": m[m.variant_id != top], "ac3plus_minus_top": m3[m3.variant_id != top3]}
    for name, s in subsets.items():
        b, se, z = ivw(s.BETA, s.SE)
        P.append(dict(trait=trait, subset=name, n_variants=len(s), sum_ac=float(s.AC.sum()), beta=b, se=se, z=z,
                      p_one_sided=float(norm.sf(z)), n_pos=int((s.BETA > 0).sum()), n_neg=int((s.BETA < 0).sum()),
                      n_nominal_pos=int(((s.Pvalue < 0.05) & (s.BETA > 0)).sum()),
                      n_nominal_neg=int(((s.Pvalue < 0.05) & (s.BETA < 0)).sum())))
    num[f"var_{trait}_top_variant_hgvsp"] = str(m.sort_values("Pvalue").iloc[0].hgvsp).split(":")[-1]
V = pd.concat(V)
cols = ["trait", "variant_id", "consequence", "hgvsp", "protein_pos", "AC", "AC_int", "AF", "BETA", "SE", "z", "Pvalue"]
V[cols].sort_values(["trait", "protein_pos", "variant_id"]).to_csv(RES / "variants.tsv", sep="\t", index=False,
                                                                   float_format="%.6g")
P = pd.DataFrame(P)
P.to_csv(RES / "variant_pools.tsv", sep="\t", index=False, float_format="%.6g")

for x in P.itertuples():
    k = f"var_{x.trait}_{x.subset}"
    num[k + "_n"], num[k + "_sum_ac"] = x.n_variants, x.sum_ac
    num[k + "_beta"], num[k + "_se"], num[k + "_z"], num[k + "_p1"] = x.beta, x.se, x.z, x.p_one_sided
    num[k + "_n_nominal_pos"], num[k + "_n_nominal_neg"] = x.n_nominal_pos, x.n_nominal_neg
    num[k + "_n_pos"], num[k + "_n_neg"] = x.n_pos, x.n_neg
r = V[V.trait == "retic_pct"]
num["hc_plof_n_variants"] = int(len(r))
num["hc_plof_sum_ac"] = float(r.AC.sum())
# exomes with a reticulocyte measurement, implied by each variant's AC / (2 AF); the carrier frequency uses these
num["n_exomes_retic_pct"] = float((r.AC / (2 * r.AF)).median())
num["hc_plof_caf"] = float(r.AC.sum() / (2 * num["n_exomes_retic_pct"]))
num["n_exomes"] = N_EXOMES
(RES / "numbers_02.json").write_text(json.dumps(num, indent=1, sort_keys=True))
pd.set_option("display.width", 220)
print(P.round(6).to_string())
print({k: num[k] for k in ("hc_plof_n_variants", "hc_plof_sum_ac", "hc_plof_caf")})
