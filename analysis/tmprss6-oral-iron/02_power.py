#!/usr/bin/env python3
"""How much power did the 2025 meta-analysis have to see the per-allele effect the biobanks show?

An allelic (per-allele) case-control test with the meta-analysis's 2,082 cases and 2,684 controls, assuming no
heterogeneity between its studies (the most favorable case; its I2 was 79%), two-sided alpha 0.05, the G-allele
frequency of All of Us controls (anemia record BI_164), and the per-allele odds ratio from each biobank outcome. Also the number of cases
(at the same control-to-case ratio) needed for 80% power, and a power curve for Fig. 1D.

Input: results/associations.tsv. Outputs: results/power.tsv, results/power_curve.tsv.
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

from common import RES, META2025, ALPHA, POWER_TARGET

df = pd.read_csv(RES / "associations.tsv", sep="\t")
ref = df[(df.cohort == "All of Us") & (df.phenotype == "BI_164")].iloc[0]
F = float(ref.af_controls)         # G-allele frequency in All of Us controls (meta-analysis across ancestry groups)
if not 0 < F < 1:
    raise RuntimeError(f"All of Us BI_164 has no control allele frequency: {ref.af_controls}")
RATIO = META2025["controls"] / META2025["cases"]


def power(or_, ncase, f=F, ratio=RATIO, alpha=ALPHA):
    """Power of a two-sided Wald test of the allelic log odds ratio (2 alleles per person)."""
    p0 = f
    p1 = or_ * p0 / (1 - p0 + or_ * p0)
    a1, a0 = 2 * ncase, 2 * ncase * ratio
    se = np.sqrt(1 / (a1 * p1) + 1 / (a1 * (1 - p1)) + 1 / (a0 * p0) + 1 / (a0 * (1 - p0)))
    z = abs(np.log(or_)) / se
    zc = norm.isf(alpha / 2)
    return norm.cdf(z - zc) + norm.cdf(-z - zc)


def cases_needed(or_, target=POWER_TARGET):
    lo, hi = 10, 10 ** 8
    while hi - lo > 1:
        m = (lo + hi) // 2
        lo, hi = (m, hi) if power(or_, m) < target else (lo, m)
    return hi


out = []
for _, r in df[(df.trait_type == "binary") & (df.group == "outcome")].drop_duplicates(["cohort", "label"]).iterrows():
    out.append(dict(cohort=r.cohort, phenotype=r.phenotype, label=r.label, or_=r.or_, n_cases=r.n_cases,
                    power_meta2025=power(r.or_, META2025["cases"]), cases_for_80=cases_needed(r.or_)))
pw = pd.DataFrame(out)
pw.to_csv(RES / "power.tsv", sep="\t", index=False)
grid = np.unique(np.round(np.logspace(np.log10(300), np.log10(200000), 200)).astype(int))
curve = pd.DataFrame({"n_cases": grid, "power": [power(ref.or_, n) for n in grid]})
curve["or_"] = ref.or_
curve.to_csv(RES / "power_curve.tsv", sep="\t", index=False)
print(pw.to_string())
print("02_power.py: done", flush=True)
