"""Contrasts behind the page (all exploratory).

1. UK Biobank, CYP2R1: colecalciferol prescriptions minus each other vitamin D field (vitamin D derivative
   prescriptions, self-reported vitamin D product, touchscreen vitamin D supplement), with the independence standard
   error and the conservative SE1 + SE2.
2. Liability-scale check for the colecalciferol versus touchscreen contrast: the logit slope per unit of liability,
   phi(t) / (K (1 - K)), at each field's prevalence K, and the touchscreen estimate expected if both fields carried
   the same liability shift.
3. Proportionality of GC to CYP2R1: if prescriptions follow total 25-hydroxyvitamin D, GC's estimate should be
   CYP2R1's estimate scaled by the ratio of their effects on measured vitamin D in the same cohort. Two z values are
   written: z combines GC's SE with CYP2R1's SE times the ratio (ignoring the SE of the ratio), and z_with_ratio also
   adds the ratio's delta-method uncertainty. The page reports z_with_ratio.
Outputs: results/uk_contrasts.tsv, results/liability.tsv, results/proportionality.tsv.
"""
import math
from pathlib import Path

import pandas as pd
from scipy.stats import norm

from sumstats import diff_conservative

HERE = Path(__file__).resolve().parent
R = HERE / "results"
aou = pd.read_csv(R / "aou_rows.tsv", sep="\t", dtype={"phenotype": str}).set_index(["gene", "phenotype"])
uk = pd.read_csv(R / "uk_rows.tsv", sep="\t").set_index(["gene", "field"])
COLE = "prescriptions-colecalciferol-both_sexes"
OTHER = ["prescriptions-vitamin_D_derivative-both_sexes", "categorical-20003-both_sexes-1140870954",
         "categorical-6155-both_sexes-4"]

# 1. UK field contrasts for CYP2R1 (and GC for completeness)
rows = []
for g in ("CYP2R1", "GC"):
    a = uk.loc[(g, COLE)]
    for f in OTHER:
        b = uk.loc[(g, f)]
        d, s, lo, hi, p = diff_conservative(a.beta, a.se, b.beta, b.se)
        si = math.hypot(a.se, b.se)
        rows.append(dict(gene=g, other=f, cole=a.beta, other_beta=b.beta, diff=d, z_cons=d / s, p_cons=p,
                         z_indep=d / si, p_indep=2 * norm.sf(abs(d) / si)))
con = pd.DataFrame(rows)
con.to_csv(R / "uk_contrasts.tsv", sep="\t", index=False, float_format="%.6g")


# 2. liability-scale check
def slope(K):
    t = norm.isf(K)
    return norm.pdf(t) / (K * (1 - K))


a, b = uk.loc[("CYP2R1", COLE)], uk.loc[("CYP2R1", "categorical-6155-both_sexes-4")]
Ka, Kb = a.n_cases / (a.n_cases + a.n_controls), b.n_cases / (b.n_cases + b.n_controls)
ratio = slope(Ka) / slope(Kb)
pd.DataFrame([dict(K_cole=Ka, K_supp=Kb, slope_cole=slope(Ka), slope_supp=slope(Kb), ratio=ratio,
                   supp_expected=a.beta / ratio, supp_observed=b.beta, supp_se=b.se)]).to_csv(
    R / "liability.tsv", sep="\t", index=False, float_format="%.6g")

# 3. GC proportional to CYP2R1
prop = []
for cohort, lab_c, lab_g, outs in (
        ("US", aou.loc[("CYP2R1", "3020149")], aou.loc[("GC", "3020149")],
         [("A11CC01", aou.loc[("CYP2R1", "A11CC01")], aou.loc[("GC", "A11CC01")]),
          ("A11CC05", aou.loc[("CYP2R1", "A11CC05")], aou.loc[("GC", "A11CC05")]),
          ("EM_232.4", aou.loc[("CYP2R1", "EM_232.4")], aou.loc[("GC", "EM_232.4")])]),
        ("UK", uk.loc[("CYP2R1", "biomarkers-30890-both_sexes-irnt")], uk.loc[("GC", "biomarkers-30890-both_sexes-irnt")],
         [("colecalciferol", uk.loc[("CYP2R1", COLE)], uk.loc[("GC", COLE)]),
          ("E55", uk.loc[("CYP2R1", "icd10-E55-both_sexes")], uk.loc[("GC", "icd10-E55-both_sexes")])])):
    r = lab_g.beta / lab_c.beta
    # standard error of the ratio by the delta method, treating the two measurement estimates as independent
    se_r = abs(r) * math.hypot(lab_g.se / lab_g.beta, lab_c.se / lab_c.beta)
    for name, c, g in outs:
        exp = c.beta * r
        se = math.hypot(g.se, c.se * abs(r))
        se_full = math.sqrt(g.se ** 2 + (c.se * r) ** 2 + (c.beta * se_r) ** 2)   # also the ratio's uncertainty
        prop.append(dict(cohort=cohort, outcome=name, lab_ratio=r, lab_ratio_se=se_r, cyp2r1=c.beta, gc_expected=exp,
                         gc_observed=g.beta, gc_se=g.se, expected_se=math.hypot(c.se * r, c.beta * se_r),
                         diff=g.beta - exp, se=se, z=(g.beta - exp) / se, se_with_ratio=se_full,
                         z_with_ratio=(g.beta - exp) / se_full))
prop = pd.DataFrame(prop)
prop.to_csv(R / "proportionality.tsv", sep="\t", index=False, float_format="%.6g")

pd.set_option("display.width", 220)
print(con.round(4).to_string())
print(pd.read_csv(R / "liability.tsv", sep="\t").round(4).to_string())
print(prop.round(4).to_string())
