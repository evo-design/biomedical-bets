#!/usr/bin/env python3
"""GTEx v8 skeletal muscle: ARHGAP36 against donor age, with and without the five composition scores, by sex, and with
the full Hardy scale; the same base model for the fetal comparator genes; medians by age decade.
Model: OLS of log2(TPM + 1) on age-bin midpoint, sex, ventilator death (Hardy 0), RIN, and ischemic time, HC3 errors.
The fold change between ages 75 and 25 is 2^(50 * age coefficient).
Donors with no Hardy-scale value are coded as non-ventilator deaths; a sensitivity fit (base_known_hardy) drops them.
Outputs: results/gtex_models.tsv, results/gtex_decades.tsv, results/gtex_score_rho.tsv, results/gtex_counts.tsv."""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

from common import FETAL_COMPARATORS, RES, SCORES

d = pd.read_csv(RES / "gtex_muscle.tsv", sep="\t", index_col=0).reset_index(drop=True)
MID = {"20-29": 25, "30-39": 35, "40-49": 45, "50-59": 55, "60-69": 65, "70-79": 75}
d["age"] = d.AGE.map(MID)
assert d.age.notna().all()
d["female"] = (d.SEX == 2).astype(float)
d["vent"] = (d.DTHHRDY == 0).astype(float)          # donors with no Hardy value count as non-ventilator deaths
d["hardy"] = d.DTHHRDY.fillna(-1).astype(int).astype(str)
gcols = [c for c in d.columns if c.isupper() and c not in ("SUBJID", "SEX", "AGE", "DTHHRDY", "SMRIN", "SMTSISCH")]
for g in gcols:
    d["l_" + g] = np.log2(d[g].astype(float) + 1)
z = lambda c: (c - c.mean()) / c.std()
for k, gl in SCORES.items():
    d[k] = pd.concat([z(d["l_" + g]) for g in gl], axis=1).mean(axis=1)

base = "age + female + vent + SMRIN + SMTSISCH"
allsc = " + ".join(SCORES)
rows = []


def fit(gene, model, formula, data):
    m = smf.ols(f"l_{gene} ~ {formula}", data=data).fit(cov_type="HC3")
    ci = m.conf_int().loc["age"]
    rows.append({"gene": gene, "model": model, "n": int(m.nobs), "beta_age": m.params["age"], "p_age": m.pvalues["age"],
                 "fc_75v25": 2 ** (50 * m.params["age"]), "fc_lo": 2 ** (50 * ci[0]), "fc_hi": 2 ** (50 * ci[1])})


fit("ARHGAP36", "base", base, d)
fit("ARHGAP36", "base_known_hardy", base, d[d.DTHHRDY.notna()])   # sensitivity: drop donors with no Hardy value
for k in SCORES:
    fit("ARHGAP36", f"plus_{k}", f"{base} + {k}", d)
fit("ARHGAP36", "all_scores", f"{base} + {allsc}", d)
fit("ARHGAP36", "men", "age + vent + SMRIN + SMTSISCH", d[d.female == 0])
fit("ARHGAP36", "women", "age + vent + SMRIN + SMTSISCH", d[d.female == 1])
fit("ARHGAP36", "men_all_scores", f"age + vent + SMRIN + SMTSISCH + {allsc}", d[d.female == 0])
fit("ARHGAP36", "women_all_scores", f"age + vent + SMRIN + SMTSISCH + {allsc}", d[d.female == 1])
fit("ARHGAP36", "hardy_categorical", "age + female + C(hardy) + SMRIN + SMTSISCH", d)
fit("ARHGAP36", "hardy_categorical_all_scores", f"age + female + C(hardy) + SMRIN + SMTSISCH + {allsc}", d)
fit("ARHGAP36", "fast_deaths_only", "age + female + SMRIN + SMTSISCH", d[d.DTHHRDY.isin([1, 2])])
fit("ARHGAP36", "plus_MYH7_MYH2_all_scores", f"{base} + l_MYH7 + l_MYH2 + {allsc}", d)
fit("ARHGAP36", "plus_MYH3_MYH8", f"{base} + l_MYH3 + l_MYH8", d)
for g in FETAL_COMPARATORS:
    fit(g, "base", base, d)
res = pd.DataFrame(rows)
res.to_csv(RES / "gtex_models.tsv", sep="\t", index=False, float_format="%.6g")

pd.DataFrame([{"key": "n_donors", "value": len(d)}, {"key": "n_missing_hardy", "value": int(d.DTHHRDY.isna().sum())}]
             ).to_csv(RES / "gtex_counts.tsv", sep="\t", index=False)
med = d.groupby("AGE").agg(n=("ARHGAP36", "size"), median_tpm=("ARHGAP36", "median"),
                           frac_ge1=("ARHGAP36", lambda s: float((s >= 1).mean())))
med.to_csv(RES / "gtex_decades.tsv", sep="\t", float_format="%.6g")

rr = []
for k in SCORES:
    r, p = stats.spearmanr(d.ARHGAP36, d[k])
    ra, pa = stats.spearmanr(d.age, d[k])
    rr.append({"score": k, "rho_arhgap36": r, "p_arhgap36": p, "rho_age": ra, "p_age": pa})
pd.DataFrame(rr).to_csv(RES / "gtex_score_rho.tsv", sep="\t", index=False, float_format="%.6g")
# per-sample values for the figure (age bin, sex, TPM)
d[["AGE", "SEX", "ARHGAP36"]].to_csv(RES / "gtex_arhgap36_by_sample.tsv", sep="\t", index=False, float_format="%.6g")
print(res[["gene", "model", "n", "fc_75v25", "p_age"]].to_string())
print(med.to_string())
