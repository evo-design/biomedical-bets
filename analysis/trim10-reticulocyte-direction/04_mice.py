#!/usr/bin/env python3
"""Hematology of Trim10 knockout mice in the International Mouse Phenotyping Consortium (IMPC) statistical results.

Rows: every IMPC hematology result for the Trim10 knockout line (genotype effect estimate in the parameter's units,
P value from the IMPC linear model, and the sex in which the effect was called when the model split by sex). A signed
z is derived from the P value for plotting. Writes results/impc_hematology.tsv and results/numbers_04.json.
"""
import json

import pandas as pd

from common import RES, load, z_from

docs = load("impc_trim10_hematology.json")["response"]["docs"]
if not docs:
    raise RuntimeError("no IMPC hematology rows")
rows = []
for d in docs:
    rows.append(dict(parameter=d["parameter_name"], allele=d["allele_symbol"], zygosity=d["zygosity"],
                     center=d["phenotyping_center"], sex=d.get("sex", "both"), estimate=d["genotype_effect_parameter_estimate"],
                     p=d["p_value"], female_mutants=d.get("female_mutant_count"), male_mutants=d.get("male_mutant_count"),
                     female_controls=d.get("female_control_count"), male_controls=d.get("male_control_count"),
                     female_estimate=d.get("female_ko_parameter_estimate"), male_estimate=d.get("male_ko_parameter_estimate"),
                     female_p=d.get("female_ko_effect_p_value"), male_p=d.get("male_ko_effect_p_value")))
I = pd.DataFrame(rows).sort_values("parameter").reset_index(drop=True)
I["z"] = [z_from(e, p) for e, p in zip(I.estimate, I.p)]
I.to_csv(RES / "impc_hematology.tsv", sep="\t", index=False, float_format="%.6g")
key = {"Mean corpuscular hemoglobin": "mch", "Mean cell volume": "mcv", "Red blood cell count": "rbc",
       "Hematocrit": "hct", "White blood cell count": "wbc", "Platelet count": "plt"}
num = {"impc_allele": I.allele.iloc[0], "impc_zygosity": I.zygosity.iloc[0], "impc_center": I.center.iloc[0],
       "impc_female_mutants": int(I.female_mutants.iloc[0]), "impc_male_mutants": int(I.male_mutants.iloc[0]),
       "impc_n_parameters": int(len(I))}
for x in I.itertuples():
    k = key.get(x.parameter)
    if k is None:
        raise RuntimeError(f"unexpected IMPC parameter {x.parameter}")
    num[f"impc_{k}_estimate"], num[f"impc_{k}_p"], num[f"impc_{k}_z"] = x.estimate, x.p, x.z
    num[f"impc_{k}_sex"] = x.sex
    if x.male_p is not None and x.male_p == x.male_p:
        num[f"impc_{k}_male_estimate"], num[f"impc_{k}_male_p"] = x.male_estimate, x.male_p
(RES / "numbers_04.json").write_text(json.dumps(num, indent=1, sort_keys=True))
pd.set_option("display.width", 250)
print(I[["parameter", "sex", "estimate", "p", "z", "female_mutants", "male_mutants", "male_estimate", "male_p"]].to_string())
