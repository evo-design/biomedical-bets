#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (results of steps 1-3 plus a few derived values)."""
import json

import pandas as pd

from common import GB_SIG, HERE, RES, signed_z

tab = pd.read_csv(RES / "burden_traits.tsv", sep="\t")
burden = json.load(open(RES / "burden.json"))
var = json.load(open(RES / "variants.json"))
stat = json.load(open(RES / "stature.json"))

rows = {}
for r in tab.itertuples():
    rows[f"{r.burden_set} | {r.trait} | {r.sex}"] = dict(beta=r.beta, se=r.se, z=r.z, p=r.p, n=int(r.n),
                                                          n_variants=int(r.n_variants))

caf = burden["caf_pLoF"]
k27 = {d["trait"].split("_inst")[0]: d for d in burden["kosmicki_s27_thbs3"]}
numbers = {
    "genebass_exomes": 394841,
    "gene_qc": {
        "caf_pLoF": caf, "caf_pLoF_pct": burden["caf_pLoF_pct"],
        "carriers_one_in": 1 / (2 * caf),
        "expected_ac_women_ffmi": burden["expected_ac_women_ffmi"],
        "lambda_gc_burden_pLoF": burden["lambda_gc_burden_pLoF"],
        "lambda_gc_burden_synonymous": burden["lambda_gc_burden_synonymous"],
        # pLoF burden z-scores divided by the square root of THBS3's pLoF genomic-control lambda (across phenotypes)
        "gc_scaled_z": {k: rows[f"pLoF | {k}"]["z"] / burden["lambda_gc_burden_pLoF"] ** 0.5
                        for k in ("BFPadjBMI | both", "BFPadjBMI | female", "FFMIadjBMI | female")},
    },
    "n_phenotypes_tested": burden["n_phenotypes_tested"],
    "n_exome_wide_hits": burden["n_exome_wide_hits"],
    "exome_wide_threshold": GB_SIG,
    "exome_wide_z": float(abs(signed_z(1.0, GB_SIG))),
    "exome_wide_hits": burden["exome_wide_hits"],
    "burden": rows,
    "sex_contrast": burden["sex_contrast"],
    "side_signals": burden["side_signals"],
    "allelic_series": var,
    "stature_check": stat,
    "kosmicki_2026_thbs3": {
        "arm_impedance_right_effect": k27["23109_Impedance_of_arm_right"]["effect"],
        "arm_impedance_right_p": k27["23109_Impedance_of_arm_right"]["p"],
        "arm_impedance_left_effect": k27["23110_Impedance_of_arm_left"]["effect"],
        "arm_impedance_left_p": k27["23110_Impedance_of_arm_left"]["p"],
        "sitting_height_effect": k27["20015_Sitting_height"]["effect"],
        "sitting_height_p": k27["20015_Sitting_height"]["p"],
        "n_height_genes": burden["kosmicki_s4_n_genes"],
        "thbs3_is_height_gene": burden["kosmicki_s4_has_thbs3"],
    },
}
json.dump(numbers, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print("numbers.json written")
