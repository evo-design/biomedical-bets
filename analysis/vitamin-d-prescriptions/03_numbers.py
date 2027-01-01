"""Collect every number shown on the page into numbers.json (from results/ only)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "results"
aou = pd.read_csv(R / "aou_rows.tsv", sep="\t", dtype={"phenotype": str})
uk = pd.read_csv(R / "uk_rows.tsv", sep="\t")
con = pd.read_csv(R / "uk_contrasts.tsv", sep="\t")
lia = pd.read_csv(R / "liability.tsv", sep="\t").iloc[0]
prop = pd.read_csv(R / "proportionality.tsv", sep="\t")
SHORT = {"biomarkers-30890-both_sexes-irnt": "vitamin_d_lab", "icd10-E55-both_sexes": "e55",
         "prescriptions-colecalciferol-both_sexes": "colecalciferol_rx",
         "prescriptions-vitamin_D_derivative-both_sexes": "vitamin_d_derivative_rx",
         "categorical-20003-both_sexes-1140870954": "vitamin_d_product_self",
         "categorical-6155-both_sexes-4": "vitamin_d_supplement"}


def f(x, nd=6):
    return float(round(float(x), nd))


def g3(x):
    return float(f"{x:.3g}")


out = {"aou": {}, "aou_cases": {}, "uk": {}, "uk_cases": {}, "uk_contrast": {}, "proportionality": {}}
for r in aou.itertuples():
    out["aou"].setdefault(r.gene, {})[r.phenotype] = {"beta": f(r.beta, 4), "se": f(r.se, 4), "p": g3(r.p),
                                                      "n": int(r.n)}
for r in aou.drop_duplicates("phenotype").itertuples():
    out["aou_cases"][r.phenotype] = {"description": r.description, "n_cases": int(r.n_cases)}
for r in uk.itertuples():
    out["uk"].setdefault(r.gene, {})[SHORT[r.field]] = {"beta": f(r.beta, 4), "se": f(r.se, 4), "p": g3(r.p)}
    out["uk_cases"][SHORT[r.field]] = int(r.n_cases)
    out.setdefault("uk_phenotype_qc", {})[SHORT[r.field]] = {"qc_eur": r.phenotype_qc_EUR, "h2_z_eur": f(r.h2_z_EUR, 2)}
for r in con.itertuples():
    out["uk_contrast"].setdefault(r.gene, {})[f"colecalciferol_rx_minus_{SHORT[r.other]}"] = {
        "diff": f(r.diff, 3), "z_cons": f(r.z_cons, 2), "z_indep": f(r.z_indep, 2), "p_cons": g3(r.p_cons)}
out["liability"] = {"slope_ratio": f(lia.ratio, 2), "supp_expected": f(lia.supp_expected, 3),
                    "supp_observed": f(lia.supp_observed, 3)}
for r in prop.itertuples():
    out["proportionality"][f"{r.cohort}_{r.outcome}"] = {"lab_ratio": f(r.lab_ratio, 2),
                                                          "gc_expected": f(r.gc_expected, 3),
                                                          "gc_observed": f(r.gc_observed, 3), "z": f(r.z, 1),
                                                          "z_with_ratio": f(r.z_with_ratio, 1)}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print("wrote numbers.json")
