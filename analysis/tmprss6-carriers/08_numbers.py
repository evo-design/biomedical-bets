#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (rounding done here, from results/)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES, D50

r = lambda x, k: float(round(float(x), k))  # noqa: E731


def sig(x, k=2):
    """Round to k significant figures (for p-values)."""
    x = float(x)
    return float(f"{x:.{k - 1}e}")


bur = pd.read_csv(RES / "burden_by_phenotype.tsv", sep="\t")
cor = pd.read_csv(RES / "carrier_or.tsv", sep="\t")
pv = pd.read_csv(RES / "plof_variants_d50.tsv", sep="\t")
loo = pd.read_csv(RES / "leave_one_out_d50.tsv", sep="\t")
red = pd.read_csv(RES / "red_cell.tsv", sep="\t")
pan = pd.read_csv(RES / "anaemia_panel.tsv", sep="\t")
pw = pd.read_csv(RES / "phewas_plof.tsv", sep="\t")
fg = json.loads((RES / "finngen_summary.json").read_text())

B = bur[bur.analysis_id == D50].set_index("mask")
C = cor[cor.analysis_id == D50].set_index("mask")
D64 = "icd_first_occurrence-130648-both_sexes--"
C64 = cor[cor.analysis_id == D64].set_index("mask")
B64 = bur[bur.analysis_id == D64].set_index("mask")
n1, n0 = int(C.loc["pLoF", "n_cases"]), int(C.loc["pLoF", "n_controls"])
a, c = int(C.loc["pLoF", "carriers_cases"]), int(C.loc["pLoF", "carriers_controls"])
N = {}
N["n_exomes"] = n1 + n0
N["d50_cases"] = n1
N["d50_controls"] = n0
N["d50_case_pct_all"] = r(100 * n1 / (n1 + n0), 1)
N["plof_variants"] = int(B.loc["pLoF", "n_alleles"])           # distinct variants, records in the same people once
N["plof_records"] = int(B.loc["pLoF", "total_variants"])         # Genebass pLoF records
same = pd.read_csv(RES / "same_carriers.tsv", sep="\t")
N["same_carrier_records"] = int(len(same))
N["same_carrier_groups"] = int(same["group"].nunique())
N["same_carrier_people"] = int(same.groupby("group")["allele_count"].first().sum())
N["plof_burden_p"] = sig(B.loc["pLoF", "p_burden"])
N["plof_burden_beta"] = r(B.loc["pLoF", "beta_burden"], 3)
N["plof_skato_p"] = sig(B.loc["pLoF", "p_skato"])
N["syn_variants"] = int(B.loc["synonymous", "n_alleles"])
N["syn_burden_p"] = r(B.loc["synonymous", "p_burden"], 2)
N["missense_variants"] = int(B.loc["missense|LC", "n_alleles"])
N["missense_burden_p"] = r(B.loc["missense|LC", "p_burden"], 3)

N["carriers"] = a + c
N["carriers_cases"] = a
N["carriers_controls"] = c
N["carrier_one_in"] = int(round((n1 + n0) / (a + c), -1))
N["carrier_case_pct"] = r(100 * a / (a + c), 1)
N["noncarrier_case_pct"] = r(100 * (n1 - a) / (n1 + n0 - a - c), 1)
N["expected_case_carriers"] = r((a + c) * n1 / (n1 + n0), 1)
# people expected to carry two different pLoF variants under random mating, N * [(sum q)^2 - sum q^2], with q the
# allele frequency of each variant; carrier counts are summed allele counts, so such people would be counted twice
q = pv.carriers.to_numpy(dtype=float) / (2 * (n1 + n0))
N["expected_two_plof_people"] = r((n1 + n0) * (q.sum() ** 2 - (q ** 2).sum()), 2)
N["carrier_or"] = r(C.loc["pLoF", "crude_or"], 2)
N["carrier_or_lo"] = r(C.loc["pLoF", "or_lo"], 2)
N["carrier_or_hi"] = r(C.loc["pLoF", "or_hi"], 2)
N["carrier_or_p"] = sig(C.loc["pLoF", "fisher_p"])
for m, k in (("synonymous", "syn"), ("missense|LC", "missense"), ("pLoF|missense|LC", "plof_missense")):
    N[f"{k}_or"] = r(C.loc[m, "crude_or"], 2)
    N[f"{k}_or_lo"] = r(C.loc[m, "or_lo"], 2)
    N[f"{k}_or_hi"] = r(C.loc[m, "or_hi"], 2)
    N[f"{k}_or_p"] = sig(C.loc[m, "fisher_p"])
N["d64_or"] = r(C64.loc["pLoF", "crude_or"], 2)
N["d64_or_lo"] = r(C64.loc["pLoF", "or_lo"], 2)
N["d64_or_hi"] = r(C64.loc["pLoF", "or_hi"], 2)
N["d64_or_p"] = sig(C64.loc["pLoF", "fisher_p"])
N["d64_burden_p"] = sig(B64.loc["pLoF", "p_burden"])
N["d64_cases"] = int(C64.loc["pLoF", "n_cases"])

# variants
N["variants_with_case_carrier"] = int((pv.carriers_cases > 0).sum())
N["variants_no_case_carrier"] = int((pv.carriers_cases == 0).sum())
top = pv[pv.carriers >= 10]
N["variants_ac10"] = int(len(top))
N["variants_below_ac10"] = int((pv.carriers < 10).sum())
N["variants_ac10_case_excess"] = int((top.carriers_cases > top.expected_cases).sum())
N["top_variant_carriers"] = int(pv.carriers.iloc[0])
N["frameshift_n"] = int((pv.consequence == "frameshift_variant").sum())
N["stop_n"] = int((pv.consequence == "stop_gained").sum())
N["splice_n"] = int(pv.consequence.str.startswith("splice").sum())
N["loo_or_min"] = r(loo.crude_or.min(), 2)
N["loo_or_max"] = r(loo.crude_or.max(), 2)
N["loo_p_max"] = sig(loo.fisher_p.max())
t = loo[loo.left_out == pv.variant_id.iloc[0]].iloc[0]
N["loo_top_or"] = r(t.crude_or, 2)
N["loo_top_p"] = sig(t.fisher_p)

# red-cell indices
for _, x in red.iterrows():
    k = f"{x['mask'].lower()}_{x['trait'].lower()}"
    N[f"{k}_sd"] = r(x.beta_ivw, 2)
    N[f"{k}_sd_lo"] = r(x.lo_ivw, 2)
    N[f"{k}_sd_hi"] = r(x.hi_ivw, 2)
    N[f"{k}_burden_p"] = sig(x.p_burden)
    N[f"{k}_burden_z"] = r(x.z_burden, 1)
N["red_cell_n"] = int(red[red["mask"] == "pLoF"].n.min())

# PheWAS and anaemia panel
N["phewas_n"] = int(len(pw))
N["phewas_binary_n"] = int(pw.binary.sum())
bonf = 0.05 / len(pw)
N["bonferroni_p"] = sig(bonf)
N["phewas_bonferroni_n"] = int((pw.Pvalue_Burden < bonf).sum())
pb = pw[pw.binary].reset_index(drop=True)
if pb.analysis_id.iloc[0] != D50:
    raise RuntimeError("D50 is not the top binary phenotype; the text must change")
N["d50_binary_rank"] = 1
N["second_binary_p"] = sig(pb.Pvalue_Burden.iloc[1])
N["binary_p_below_1e3"] = int((pb.Pvalue_Burden < 1e-3).sum())
P = pan[pan["mask"] == "pLoF"].set_index("analysis_id")
lab = {"categorical-20002-both_sexes-1330-": "self_ida", "icd_first_occurrence-130646-both_sexes--": "d63",
       "icd_first_occurrence-130624-both_sexes--": "d51", "icd_first_occurrence-130626-both_sexes--": "d52",
       "categorical-20002-both_sexes-1331-": "pernicious"}
for aid, k in lab.items():
    N[f"{k}_burden_p"] = r(P.loc[aid, "p"], 3) if P.loc[aid, "p"] < 0.1 else r(P.loc[aid, "p"], 2)
    N[f"{k}_cases"] = int(P.loc[aid, "n_cases"])

# FinnGen
N["finngen_variants"] = fg["n_variants"]
N["finngen_rare"] = fg["n_rare"]
N["finngen_lof"] = fg["n_lof"]
N["finngen_ukb_plof_present"] = fg["n_ukb_plof_present"]

(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
