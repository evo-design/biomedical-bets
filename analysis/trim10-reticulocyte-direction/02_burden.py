#!/usr/bin/env python3
"""Gene-burden results (Genebass pLoF set) for TRIM10 across red-cell and reticulocyte traits.

For each trait: BETA_Burden and P_burden as served by Genebass, the signed z (from P and the sign of beta) and
SE = |beta / z|. Writes results/burden_traits.tsv and results/numbers_02.json.
"""
import json

import pandas as pd

from common import ENS, TRAITS, RES, load, z_from

d = load("gb_phewas_TRIM10_pLoF.json")
pw = pd.DataFrame(d["phewas"])
if pw.gene_id.iloc[0] != ENS or set(pw.annotation) != {"pLoF"}:
    raise RuntimeError("unexpected Genebass PheWAS content")
pw["phenocode"] = pw.phenocode.astype(str)
rows = []
for code, name in TRAITS.items():
    s = pw[(pw.phenocode == code) & (pw.trait_type == "continuous") & (pw.pheno_sex == "both_sexes")
           & (pw.modifier.fillna("") == "irnt")]
    if len(s) != 1:
        raise RuntimeError(f"field {code}: {len(s)} rows")
    s = s.iloc[0]
    b, p = float(s.BETA_Burden), float(s.Pvalue_Burden)
    z = z_from(b, p)
    rows.append(dict(field=code, trait=name, beta=b, p=p, z=z, se=abs(b / z), total_variants=int(s.total_variants)))
B = pd.DataFrame(rows)
B.to_csv(RES / "burden_traits.tsv", sep="\t", index=False, float_format="%.6g")
num = {}
for x in B.itertuples():
    num[f"gb_{x.trait}_beta"], num[f"gb_{x.trait}_p"], num[f"gb_{x.trait}_z"] = x.beta, x.p, x.z
num["gb_burden_total_variants"] = int(B[B.trait == "mrv"].total_variants.iloc[0])
(RES / "numbers_02.json").write_text(json.dumps(num, indent=1, sort_keys=True))
print(B.round(6).to_string())
