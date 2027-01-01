#!/usr/bin/env python3
"""Derived statistics from results/lookups.tsv.

All MVP quantities are African-ancestry analyses; quantitative traits are inverse-normal transformed (SD units) and
type 2 diabetes (T2D, phecode 250.2) is a log odds ratio per allele.

  1. Glucose against HbA1c for the haplotype (rs145091408-G): ratio and its 95% interval (glucose interval divided
     by the HbA1c estimate).
  2. Diagnosis codes per unit HbA1c: T2D log OR divided by the HbA1c beta for the haplotype and the controls.
  3. Glycaemic calibration (exploratory): T2D log OR per SD of glucose for the two glycaemic controls (TCF7L2, MTNR1B);
     the glucose shift that would be needed if the haplotype's T2D association were glycaemic, against the observed
     glucose beta (z = (observed - implied) / SE).
  4. Threshold bound (exploratory): the per-allele T2D log OR expected if T2D codes were assigned purely by an HbA1c
     threshold (liability = HbA1c in SD units, threshold set at the MVP case fraction), for any HbA1c shift; used
     for the curve in Fig. 1D and the haplotype's observed fraction of it.
  5. MAGIC 2021: inverse-variance-weighted (IVW) mean of the African-American and Ugandan HbA1c betas (% units).
  6. Illustration (an assumption-driven model, not data): with HbA1c normally distributed, genotype classes in
     Hardy-Weinberg proportions shifted by 0, b and 2b SD, and a threshold placed so that a fraction q of everyone is
     above it, the change per 100,000 carriers-and-non-carriers in HbA1c-flagged people relative to a population
     without the allele, at q = 12% (and 6%, 20% as sensitivity).

Writes results/tests.json.
"""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
L = pd.read_csv(RES / "lookups.tsv", sep="\t")


def g(cohort, trait, variant):
    m = L[(L.cohort == cohort) & (L.trait == trait) & (L.variant == variant)]
    if len(m) != 1:
        raise RuntimeError(f"{len(m)} rows for {cohort} {trait} {variant}")
    return m.iloc[0]


MVP = "MVP African ancestry"
T = {}
H, G, D = (g(MVP, t, "rs145091408") for t in ("HbA1c", "glucose", "T2D_250.2"))

# 1. glucose against HbA1c
T["mvp_glucose_ratio"] = G.beta / H.beta
T["mvp_glucose_ratio_ci"] = sorted([G.ci_lo / H.beta, G.ci_hi / H.beta])

# 2. T2D log OR per SD HbA1c, haplotype and controls
per = {}
for v in ("rs145091408", "rs11887523", "rs114686503", "rs7903146", "rs10830963", "rs334"):
    h, gl, d = (g(MVP, t, v) for t in ("HbA1c", "glucose", "T2D_250.2"))
    per[v] = dict(t2d_per_hba1c=d.beta / h.beta, glucose_per_hba1c=gl.beta / h.beta, t2d_per_glucose=d.beta / gl.beta)
T["per_unit"] = per

# 3. glycaemic calibration
slopes = {v: per[v]["t2d_per_glucose"] for v in ("rs7903146", "rs10830963")}
T["glycaemic_t2d_per_glucose_sd"] = slopes
implied = {v: D.beta / s for v, s in slopes.items()}
T["implied_glucose_if_glycaemic"] = implied
# z of the observed glucose effect against the implied one, with the sampling error of both (delta method: the
# haplotype's T2D estimate and the control's T2D and glucose estimates, all treated as independent)
var_implied = {}
for v, i in implied.items():
    dc, gc = g(MVP, "T2D_250.2", v), g(MVP, "glucose", v)
    var_implied[v] = i ** 2 * ((D.se / D.beta) ** 2 + (dc.se / dc.beta) ** 2 + (gc.se / gc.beta) ** 2)
T["implied_glucose_se"] = {v: math.sqrt(x) for v, x in var_implied.items()}
T["implied_glucose_z"] = {v: (G.beta - i) / math.sqrt(G.se ** 2 + var_implied[v]) for v, i in implied.items()}
T["implied_glucose_z_observed_error_only"] = {v: (G.beta - i) / G.se for v, i in implied.items()}

# 4. threshold bound
prev = D.n_cases / (D.n_cases + D.n_controls)
t0 = stats.norm.isf(prev)


def bound(shift):
    p1 = stats.norm.sf(t0 - shift)
    return math.log(p1 / (1 - p1)) - math.log(prev / (1 - prev))


T["mvp_t2d_case_fraction"] = prev
T["threshold_bound_logor"] = bound(H.beta)
T["observed_fraction_of_bound"] = D.beta / bound(H.beta)
T["threshold_curve"] = [[float(x), bound(float(x))] for x in np.round(np.linspace(-0.25, 0.15, 81), 4)]

# 5. MAGIC IVW of African-American and Ugandan HbA1c (% units)
a, u = g("MAGIC African American", "HbA1c", "rs145091408"), g("MAGIC Uganda", "HbA1c", "rs145091408")
w = np.array([1 / a.se ** 2, 1 / u.se ** 2])
b = float((w * np.array([a.beta, u.beta])).sum() / w.sum())
se = float(w.sum() ** -0.5)
T["magic_ivw_hba1c"] = dict(beta=b, se=se, p=float(2 * stats.norm.sf(abs(b / se))))


# 6. illustration
def reclass(beta, af, q):
    gw = [(1 - af) ** 2, 2 * af * (1 - af), af ** 2]
    t = optimize.brentq(lambda t: sum(wk * stats.norm.sf(t - k * beta) for k, wk in enumerate(gw)) - q, -10, 10)
    fr = [stats.norm.sf(t - k * beta) for k in range(3)]
    return dict(threshold=t, frac_noncarrier=fr[0], frac_het=fr[1], frac_hom=fr[2], change_per_100k=(q - fr[0]) * 1e5)


af = float(H.allele_freq)
T["illustration"] = {f"q{int(q * 100)}": reclass(float(H.beta), af, q) for q in (0.06, 0.12, 0.20)}

(RES / "tests.json").write_text(json.dumps(T, indent=1, sort_keys=True))
print(json.dumps({k: v for k, v in T.items() if k != "threshold_curve"}, indent=1, sort_keys=True))
