#!/usr/bin/env python3
"""Per-variant view of the TRIM10 truncating-variant signal in UK Biobank exomes (Genebass single-variant results).

Variants: TRIM10 variants that Genebass annotates as high-confidence loss of function (LOFTEE 'HC') with a
single-variant result for the trait. Genebass serves BETA (per allele, in SD of the inverse-normal transformed trait)
and P but no SE, so SE = |BETA / z| with z from the two-sided P. Pooled effects are inverse-variance weighted (IVW).
Subsets: all variants; variants seen at least three times (AC >= 3); and AC >= 3 without the variant with the
smallest P (leave-top-out). Direction counts use the expected sign of each trait under the hypothesis (larger
reticulocytes and red cells, fewer reticulocytes). For the leave-top-out variant, both its share of the summed
single-variant chi-square and its share of the inverse-variance weight in the AC >= 3 pool are saved.
Allele counts in the single-variant results are counted among the participants with a value for the trait, so the
carrier frequency uses that number (AC / (2 AF), median over variants) instead of all 394,841 exomes.
Writes results/variants.tsv, results/variant_pools.tsv, results/numbers_03.json.
"""
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import VA_TRAITS, N_EXOMES, RES, load, ivw

SIGN = {"mrv": 1, "mcv": 1, "retic_count": -1, "retic_pct": -1}
vq = pd.DataFrame(load("gb_vqc_TRIM10.json"))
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
    va = pd.DataFrame(load(f"gb_va_TRIM10_continuous-{field}-both_sexes--irnt.json"))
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
    sg = SIGN[trait]
    m3 = m[m.AC_int >= 3]
    top3 = m3.sort_values("Pvalue").iloc[0].variant_id
    for name, s in {"all": m, "ac3plus": m3, "ac3plus_minus_top": m3[m3.variant_id != top3]}.items():
        b, se, z = ivw(s.BETA, s.SE)
        P.append(dict(trait=trait, subset=name, n_variants=len(s), sum_ac=float(s.AC.sum()), beta=b, se=se, z=z,
                      p_one_sided=float(norm.sf(sg * z)),
                      n_expected_dir=int((np.sign(s.BETA) == sg).sum()), n_other_dir=int((np.sign(s.BETA) == -sg).sum()),
                      n_nominal_expected=int(((s.Pvalue < 0.05) & (np.sign(s.BETA) == sg)).sum()),
                      n_nominal_other=int(((s.Pvalue < 0.05) & (np.sign(s.BETA) == -sg)).sum())))
    t = m3[m3.variant_id == top3].iloc[0]
    chi = (m3.z ** 2).sum()
    num[f"var_{trait}_ac3_top_chi2_share"] = float(t.z ** 2 / chi)
    num[f"var_{trait}_ac3_top_weight_share"] = float(t.SE ** -2 / (m3.SE ** -2).sum())
    num[f"var_{trait}_ac3_top_ac"] = int(t.AC_int)
    num[f"var_{trait}_ac3_top_hgvsp"] = str(t.hgvsp).split(":")[-1]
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
    num[k + "_n_expected_dir"], num[k + "_n_other_dir"] = x.n_expected_dir, x.n_other_dir
    num[k + "_n_nominal_expected"], num[k + "_n_nominal_other"] = x.n_nominal_expected, x.n_nominal_other
r = V[V.trait == "mrv"]
num["hc_plof_n_variants"] = int(len(r))
num["hc_plof_sum_ac"] = float(r.AC.sum())
n_tested = r.AC / (2 * r.AF)
num["hc_plof_n_tested"] = float(n_tested.median())
num["hc_plof_n_tested_min"], num["hc_plof_n_tested_max"] = float(n_tested.min()), float(n_tested.max())
num["hc_plof_caf"] = float(r.AC.sum() / (2 * num["hc_plof_n_tested"]))
num["hc_plof_n_stop_gained"] = int((r.consequence == "stop_gained").sum())
num["hc_plof_n_frameshift"] = int((r.consequence == "frameshift_variant").sum())
num["n_exomes"] = N_EXOMES
(RES / "numbers_03.json").write_text(json.dumps(num, indent=1, sort_keys=True))
pd.set_option("display.width", 250)
print(P.round(6).to_string())
print({k: v for k, v in num.items() if k.startswith("hc_") or "top" in k})
