#!/usr/bin/env python3
"""Gene-burden results (Genebass pLoF set) for R3HDM4 and the spherocytosis genes ANK1 and SPTB.

For each gene and trait: BETA_Burden and P_burden as served by Genebass, the signed z (from P and the sign of beta)
and SE = |beta / z|. Then
  - contrasts R3HDM4 minus each control: z_diff = (b1 - b2) / sqrt(se1^2 + se2^2), two-sided P;
  - what R3HDM4 would show for bilirubin and HbA1c if its reticulocyte rise came from hemolysis like that of a
    control: the control's ratio (trait / reticulocyte percentage) times R3HDM4's reticulocyte value, computed both on
    the z scale and on the beta scale, with the deviation of R3HDM4's observed beta from the
    beta-scale expectation in units of its SE, and in units of the combined SE of the observation and the expectation
    (delta method, the three effects treated as independent).
Writes results/burden_traits.tsv, results/contrasts.tsv, results/hemolysis_expectation.tsv, results/numbers_01.json.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import GENES, CONTROLS, TRAITS, RES, load, z_from

rows = []
for sym, ens in GENES.items():
    d = load(f"gb_phewas_{sym}_pLoF.json")
    pw = pd.DataFrame(d["phewas"])
    if pw.gene_id.iloc[0] != ens or set(pw.annotation) != {"pLoF"}:
        raise RuntimeError(f"unexpected PheWAS content for {sym}")
    pw["phenocode"] = pw.phenocode.astype(str)
    for code, name in TRAITS.items():
        s = pw[(pw.phenocode == code) & (pw.trait_type == "continuous") & (pw.pheno_sex == "both_sexes")
               & (pw.modifier.fillna("") == "irnt")]
        if len(s) != 1:
            raise RuntimeError(f"{sym} field {code}: {len(s)} rows")
        s = s.iloc[0]
        b, p = float(s.BETA_Burden), float(s.Pvalue_Burden)
        z = z_from(b, p)
        rows.append(dict(gene=sym, field=code, trait=name, beta=b, p=p, z=z, se=abs(b / z),
                         total_variants=int(s.total_variants)))
B = pd.DataFrame(rows).sort_values(["gene", "field"]).reset_index(drop=True)
B.to_csv(RES / "burden_traits.tsv", sep="\t", index=False, float_format="%.6g")


def get(g, t):
    r = B[(B.gene == g) & (B.trait == t)]
    if len(r) != 1:
        raise KeyError((g, t))
    return r.iloc[0]


# ---------------------------------------------------------------- contrasts R3HDM4 minus control
C = []
for t in TRAITS.values():
    a = get("R3HDM4", t)
    for c in CONTROLS:
        b = get(c, t)
        zd = (a.beta - b.beta) / np.sqrt(a.se ** 2 + b.se ** 2)
        C.append(dict(trait=t, control=c, beta_r3hdm4=a.beta, beta_control=b.beta, z_diff=zd,
                      p_two_sided=float(2 * norm.sf(abs(zd)))))
C = pd.DataFrame(C)
C.to_csv(RES / "contrasts.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- expectation under a hemolysis model
E = []
r = get("R3HDM4", "retic_pct")
for t in ("bilirubin", "hba1c", "irf", "mscv"):
    obs = get("R3HDM4", t)
    for c in CONTROLS:
        cr, ct = get(c, "retic_pct"), get(c, t)
        exp_z = r.z * ct.z / cr.z
        exp_b = r.beta * ct.beta / cr.beta
        # standard error of the expectation by the delta method, treating the three effects as independent
        se_exp = abs(exp_b) * np.sqrt((r.se / r.beta) ** 2 + (ct.se / ct.beta) ** 2 + (cr.se / cr.beta) ** 2)
        E.append(dict(trait=t, control=c, observed_z=obs.z, expected_z=exp_z, observed_beta=obs.beta,
                      expected_beta=exp_b, deviation_in_se=(obs.beta - exp_b) / obs.se,
                      deviation_in_combined_se=(obs.beta - exp_b) / np.sqrt(obs.se ** 2 + se_exp ** 2)))
E = pd.DataFrame(E)
E.to_csv(RES / "hemolysis_expectation.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- numbers
num = {}
for x in B.itertuples():
    k = f"gb_{x.gene}_{x.trait}"
    num[k + "_beta"], num[k + "_p"], num[k + "_z"], num[k + "_se"] = x.beta, x.p, x.z, x.se
num["gb_R3HDM4_burden_total_variants"] = int(get("R3HDM4", "retic_pct").total_variants)
for x in C.itertuples():
    num[f"contrast_{x.trait}_vs_{x.control}_z"] = x.z_diff
    num[f"contrast_{x.trait}_vs_{x.control}_p"] = x.p_two_sided
for x in E.itertuples():
    num[f"hemolysis_expected_{x.trait}_from_{x.control}_z"] = x.expected_z
    num[f"hemolysis_expected_{x.trait}_from_{x.control}_beta"] = x.expected_beta
    num[f"hemolysis_expected_{x.trait}_from_{x.control}_deviation_se"] = x.deviation_in_se
    num[f"hemolysis_expected_{x.trait}_from_{x.control}_deviation_combined_se"] = x.deviation_in_combined_se
(RES / "numbers_01.json").write_text(json.dumps(num, indent=1, sort_keys=True))

pd.set_option("display.width", 200)
print(B.pivot(index="trait", columns="gene", values="z").round(2).to_string())
print(C.round(4).to_string())
print(E.round(3).to_string())
