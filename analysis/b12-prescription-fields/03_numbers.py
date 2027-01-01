"""Collect every number shown on the page into numbers.json (from results/ only)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "results"
aou = pd.read_csv(R / "aou_rows.tsv", sep="\t", dtype={"phenotype": str})
uk = pd.read_csv(R / "uk_rows.tsv", sep="\t")
con = pd.read_csv(R / "uk_contrasts.tsv", sep="\t")
lia = pd.read_csv(R / "liability.tsv", sep="\t")
dil = pd.read_csv(R / "us_dilution.tsv", sep="\t").set_index("gene")


def f(x, nd=6):
    return float(round(float(x), nd))


def g3(x):
    return float(f"{x:.3g}")


SHORT = {"prescriptions-hydroxocobalamin-both_sexes": "hydroxocobalamin_rx",
         "prescriptions-vitamin_B12-both_sexes": "vitamin_b12_rx",
         "categorical-20003-both_sexes-1140870570": "b12_preparation_self",
         "categorical-6155-both_sexes-2": "vitamin_b_supplement",
         "categorical-20084-both_sexes-477": "b12_supplement_recall",
         "prescriptions-colecalciferol-both_sexes": "colecalciferol_rx",
         "prescriptions-vitamin_D_derivative-both_sexes": "vitamin_d_derivative_rx",
         "categorical-20003-both_sexes-1140870954": "vitamin_d_product_self",
         "categorical-6155-both_sexes-4": "vitamin_d_supplement"}

out = {"uk": {}, "uk_cases": {}, "uk_contrast": {}, "aou": {}, "aou_cases": {}, "us_dilution": {}, "liability": {}}
for r in uk.itertuples():
    out["uk"].setdefault(r.gene, {})[SHORT[r.field]] = {"beta": f(r.beta, 4), "se": f(r.se, 4), "p": g3(r.p)}
    out["uk_cases"][SHORT[r.field]] = int(r.n_cases)
for r in con.itertuples():
    k = f"{SHORT[r.specific]}_minus_{SHORT[r.broad]}"
    out["uk_contrast"].setdefault(k, {})[r.gene] = {"diff": f(r.diff, 3), "z_cons": f(r.z_cons, 1),
                                                     "z_indep": f(r.z_indep, 1), "p_cons": g3(r.p_cons)}
for r in aou.itertuples():
    out["aou"].setdefault(r.gene, {})[r.phenotype] = {"beta": f(r.beta, 4), "se": f(r.se, 4), "p": g3(r.p)}
for r in aou.drop_duplicates("phenotype").itertuples():
    out["aou_cases"][r.phenotype] = {"description": r.description, "n_cases": int(r.n_cases),
                                     "n_ancestry_groups": int(r.n_pops)}
nc = aou.drop_duplicates("phenotype").set_index("phenotype").n_cases
# the three subclasses together have more cases than the whole class, so at least this many people are in two or more
out["aou_subclass_case_excess"] = int(nc["B03BA01"] + nc["B03BA02"] + nc["B03BA53"] - nc["B03BA"])
for g, r in dil.iterrows():
    out["us_dilution"][g] = {"diff": f(r["diff"], 3), "z_cons": f(r.z_cons, 1), "p_cons": g3(r.p_cons),
                             "expected": f(r.expected, 4), "observed": f(r.b03ba, 4),
                             "obs_minus_exp_z": f(r.obs_minus_exp_z, 1),
                             "expected_disjoint": f(r.expected_disjoint, 5),
                             "obs_minus_exp_disjoint_z": f(r.obs_minus_exp_disjoint_z, 1)}
out["us_dilution_share"] = f(dil.f.iloc[0], 3)
out["us_dilution_share_b03ba02"] = f(dil.f02.iloc[0], 3)
out["uk_phenotype_qc_EUR"] = {SHORT[k]: v for k, v in uk.drop_duplicates("field").set_index("field")
                              .phenotype_qc_EUR.items()}
ori = pd.read_csv(R / "vitd_orientation.tsv", sep="\t")
out["vitd_orientation"] = {r.gene: {"allele": r.allele, "beta_sd": f(r.beta_sd, 3), "neglog10_p": f(r.neglog10_p, 0)}
                           for r in ori.itertuples()}
for r in lia.itertuples():
    key = SHORT.get(r.field, r.field)
    out["liability"][f"{r.source}_{key}"] = {"K": f(r.K, 4), "slope": f(r.slope, 2)}
li = lia.set_index("field").slope
out["liability_ratio_hydroxocobalamin_vs_vitamin_b"] = f(li["prescriptions-hydroxocobalamin-both_sexes"]
                                                         / li["categorical-6155-both_sexes-2"], 2)
out["n_b12_loci"] = 4
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print("wrote numbers.json")
