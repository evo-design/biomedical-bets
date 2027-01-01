"""Contrasts behind the page (all exploratory).

1. UK Biobank (Pan-UKB, European ancestry): for each B12 locus, the log odds for a specific B12 product (GP-record
   hydroxocobalamin prescription; self-reported B12 preparation) minus the log odds for a broad supplement field
   (touchscreen 'vitamin B supplement', 6155-2; 24-hour recall 'vitamin B12 supplement', 20084-477). Two standard
   errors: sqrt(SE1^2 + SE2^2) if the fields were independent, and SE1 + SE2, which bounds the difference for any
   correlation between the estimates (the fields share controls and some people).
2. Liability-scale check: the logit slope per unit of liability, phi(t) / (K (1 - K)) at prevalence K, for each field.
   If the specific-versus-broad gap were a prevalence artefact these slopes would differ about as much as the effects.
3. All of Us: the cyanocobalamin class (B03BA01) minus the whole vitamin B12 class (B03BA) per locus, with SE1 + SE2,
   and the expected whole-class estimate if only the B03BA01 cases carried signal: f x beta(B03BA01), with
   f = n_cases(B03BA01) / n_cases(B03BA) (the B03BA01 cases are part of the B03BA cases). That expectation treats
   every case outside B03BA01 as carrying no signal, which holds only if the B03BA02 cases (which carry a similar
   signal) fall almost entirely within B03BA01; the summary statistics cannot show the overlap. The other bound,
   if the B03BA02 cases were all outside B03BA01, is (n01 beta01 + n02 beta02) / n(B03BA). The observed whole-class
   estimate is compared with each expectation using the conservative standard error, SE(B03BA) + f x SE(B03BA01)
   (+ f02 x SE(B03BA02) for the second), which bounds the difference for any correlation between the estimates.
Outputs: results/uk_contrasts.tsv, results/liability.tsv, results/us_dilution.tsv.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

from sumstats import diff_conservative

HERE = Path(__file__).resolve().parent
R = HERE / "results"
aou = pd.read_csv(R / "aou_rows.tsv", sep="\t", dtype={"phenotype": str})
uk = pd.read_csv(R / "uk_rows.tsv", sep="\t")
GENES = ["TCN1", "FUT2", "CUBN", "TCN2"]
HYDROX = "prescriptions-hydroxocobalamin-both_sexes"
PREP = "categorical-20003-both_sexes-1140870570"
VITB = "categorical-6155-both_sexes-2"
RECALL = "categorical-20084-both_sexes-477"


def u(gene, field):
    r = uk[(uk.gene == gene) & (uk.field == field)]
    if len(r) != 1:
        raise ValueError(f"{gene} {field}: {len(r)} rows")
    return r.iloc[0]


# 1. UK specific minus broad
rows = []
for spec, broad in ((HYDROX, VITB), (PREP, VITB), (HYDROX, RECALL)):
    for g in GENES:
        a, b = u(g, spec), u(g, broad)
        d, s, lo, hi, p = diff_conservative(a.beta, a.se, b.beta, b.se)
        s_ind = float(np.hypot(a.se, b.se))
        rows.append(dict(specific=spec, broad=broad, gene=g, spec_beta=a.beta, broad_beta=b.beta, diff=d,
                         se_cons=s, z_cons=d / s, p_cons=p, se_indep=s_ind, z_indep=d / s_ind,
                         p_indep=2 * norm.sf(abs(d) / s_ind)))
con = pd.DataFrame(rows)
con.to_csv(R / "uk_contrasts.tsv", sep="\t", index=False, float_format="%.6g")

# 2. liability-scale slopes
lia = []
for f, g in uk[uk.group == "B12"].groupby("field"):
    r = g.iloc[0]
    K = r.n_cases / (r.n_cases + r.n_controls)
    t = norm.isf(K)
    lia.append(dict(source="UK", field=f, n_cases=r.n_cases, n_controls=r.n_controls, K=K,
                    slope=norm.pdf(t) / (K * (1 - K))))
for p, g in aou[aou.phenotype != "3000593"].groupby("phenotype"):
    r = g.iloc[0]
    K = r.n_cases / (r.n_cases + r.n_controls)
    t = norm.isf(K)
    lia.append(dict(source="US", field=p, n_cases=r.n_cases, n_controls=r.n_controls, K=K,
                    slope=norm.pdf(t) / (K * (1 - K))))
lia = pd.DataFrame(lia)
lia.to_csv(R / "liability.tsv", sep="\t", index=False, float_format="%.6g")

# 3. All of Us class contrast and dilution expectation
x = aou.set_index(["gene", "phenotype"])
f_share = x.loc[("TCN1", "B03BA01"), "n_cases"] / x.loc[("TCN1", "B03BA"), "n_cases"]
f02 = x.loc[("TCN1", "B03BA02"), "n_cases"] / x.loc[("TCN1", "B03BA"), "n_cases"]
dil = []
for g in GENES:
    s, w = x.loc[(g, "B03BA01")], x.loc[(g, "B03BA")]
    d, se, lo, hi, p = diff_conservative(s.beta, s.se, w.beta, w.se)
    s02 = x.loc[(g, "B03BA02")]
    exp = f_share * s.beta
    exp_dis = exp + f02 * s02.beta
    exp_se = w.se + f_share * s.se                  # conservative: bounds any correlation between the estimates
    exp_dis_se = exp_se + f02 * s02.se
    dil.append(dict(gene=g, b03ba01=s.beta, b03ba01_se=s.se, b03ba=w.beta, b03ba_se=w.se, diff=d, diff_se=se,
                    z_cons=d / se, p_cons=p, f=f_share, expected=exp, obs_minus_exp_se=exp_se,
                    obs_minus_exp_z=(w.beta - exp) / exp_se,
                    f02=f02, expected_disjoint=exp_dis, obs_minus_exp_disjoint_se=exp_dis_se,
                    obs_minus_exp_disjoint_z=(w.beta - exp_dis) / exp_dis_se,
                    b03ba02=s02.beta, b03ba02_se=s02.se, b03ba53=x.loc[(g, "B03BA53"), "beta"],
                    b03ba53_p=x.loc[(g, "B03BA53"), "p"], b12_lab=x.loc[(g, "3000593"), "beta"]))
dil = pd.DataFrame(dil)
dil.to_csv(R / "us_dilution.tsv", sep="\t", index=False, float_format="%.6g")

pd.set_option("display.width", 220)
print(con.round(4).to_string())
print(lia.round(4).to_string())
print(dil.round(4).to_string())
