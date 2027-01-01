#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (rounding done here, from results/)."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES

df = pd.read_csv(RES / "associations.tsv", sep="\t")
pw = pd.read_csv(RES / "power.tsv", sep="\t")
r = lambda x, k: float(round(float(x), k))  # noqa: E731
sig = lambda x, k=2: float(f"{float(x):.{k - 1}e}")  # noqa: E731

N = {}
key = {("All of Us", "BI_164"): "aou_anaemia", ("All of Us", "BI_164.1"): "aou_microcytic",
       ("All of Us", "EM_247.88"): "aou_irondef", ("All of Us", "B03AA"): "aou_oral_iron",
       ("All of Us", "B03AB"): "aou_trivalent", ("All of Us", "B03AD"): "aou_iron_folic",
       ("All of Us", "B03AE"): "aou_iron_other", ("All of Us", "B03A"): "aou_any_iron",
       ("All of Us", "3002400"): "aou_serum_iron", ("All of Us", "3000963"): "aou_hb",
       ("All of Us", "3023599"): "aou_mcv", ("All of Us", "3001122"): "aou_ferritin",
       ("UK Biobank", "icd10-D50-both_sexes"): "ukb_d50",
       ("UK Biobank", "prescriptions-iron_supplement-both_sexes"): "ukb_iron_rx",
       ("UK Biobank", "continuous-30020-both_sexes-irnt"): "ukb_hb",
       ("UK Biobank", "continuous-30040-both_sexes-irnt"): "ukb_mcv",
       ("FinnGen", "D3_ANAEMIA_IRONDEF"): "fg_ida", ("FinnGen", "D3_ANAEMIA"): "fg_anaemia"}
d = df.drop_duplicates(["cohort", "phenotype"]).set_index(["cohort", "phenotype"])
for (c, p), k in key.items():
    x = d.loc[(c, p)]
    N[f"{k}_beta"] = r(x.beta, 3)
    N[f"{k}_beta4"] = r(x.beta, 4)
    N[f"{k}_p"] = sig(x.p) if x.p > 0 else None
    N[f"{k}_neglog10p"] = r(x.neglog10p, 0)
    N[f"{k}_cases"] = int(x.n_cases)
    if x.trait_type == "binary":
        N[f"{k}_controls"] = int(x.n_controls)
        N[f"{k}_or"] = r(x.or_, 2)
        N[f"{k}_or_lo"] = r(x.or_lo, 2)
        N[f"{k}_or_hi"] = r(x.or_hi, 2)
        N[f"{k}_or3"] = r(x.or_, 3)
        N[f"{k}_pct_lower"] = r(100 * (1 - x.or_), 1)
        N[f"{k}_or_per_A"] = r(1 / x.or_, 2)
    else:
        N[f"{k}_lo"] = r(x.lo, 3)
        N[f"{k}_hi"] = r(x.hi, 3)
    if not np.isnan(x.p_het):
        N[f"{k}_p_het"] = r(x.p_het, 2) if x.p_het >= 0.01 else sig(x.p_het)
N = {k: v for k, v in N.items() if v is not None}
N["aou_g_freq"] = r(d.loc[("All of Us", "BI_164")].af, 2)
N["aou_g_freq_controls"] = r(d.loc[("All of Us", "BI_164")].af_controls, 2)   # used in the power calculation
N["ukb_g_freq"] = r(d.loc[("UK Biobank", "icd10-D50-both_sexes")].af, 2)
N["fg_g_freq"] = r(d.loc[("FinnGen", "D3_ANAEMIA_IRONDEF")].af, 2)
out = df[(df.group == "outcome") & (df.trait_type == "binary")].drop_duplicates(["cohort", "label"])
N["biobank_or_min"] = r(out.or_.min(), 2)
N["biobank_or_max"] = r(out.or_.max(), 2)
N["biobank_or_per_A_min"] = r(1 / out.or_.max(), 2)
N["biobank_or_per_A_max"] = r(1 / out.or_.min(), 2)
N["biobank_outcomes_n"] = int(len(out))
N["biobank_outcomes_p_lt_1e3"] = int((out.p < 1e-3).sum())
N["ukb_rx_flag_insignificant_h2"] = bool(d.loc[("UK Biobank", "prescriptions-iron_supplement-both_sexes")].flag == "h2_z_insignificant")
P = pw.set_index(["cohort", "phenotype"])
N["power_aou_anaemia_pct"] = r(100 * P.loc[("All of Us", "BI_164"), "power_meta2025"], 0)
N["power_min_pct"] = r(100 * pw.power_meta2025.min(), 0)
N["power_max_pct"] = r(100 * pw.power_meta2025.max(), 0)
N["cases_for_80_aou_anaemia"] = int(round(P.loc[("All of Us", "BI_164"), "cases_for_80"], -2))
N["cases_for_80_aou_oral_iron"] = int(round(P.loc[("All of Us", "B03AA"), "cases_for_80"], -2))
N["cases_for_80_min"] = int(round(pw.cases_for_80.min(), -2))
N["cases_for_80_max"] = int(round(pw.cases_for_80.max(), -2))
(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
