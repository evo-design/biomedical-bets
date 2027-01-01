#!/usr/bin/env python3
"""Derived statistics from results/lookups.tsv.

Every variant is oriented to its HbA1c-raising allele. MVP and Pan-UK Biobank quantitative traits are inverse-normal
transformed (SD units); type 2 diabetes (T2D) is a log odds ratio per allele; MAGIC HbA1c is in % units and fasting
glucose in mmol/L.

  1. Glucose against HbA1c in MVP (glucose of unknown fasting status): ratio for every variant, and for rs7679687 its
     95% interval (glucose interval divided by the HbA1c estimate).
  2. Fasting glucose against HbA1c in MAGIC (European ancestry): ratio with a delta-method standard error for every
     variant; the range over the three glycaemic calibrators (MTNR1B, TCF7L2, GCK) and the three red-cell calibrators
     (HK1, SPTA1, ANK1); and the share of rs7679687's HbA1c effect that would be glycaemic if its ratio were a mix of
     a red-cell ratio of zero and a glycaemic ratio anywhere in the calibrator range (ratio / max to ratio / min).
  3. T2D log odds per SD of HbA1c, in MVP (MVP T2D / MVP HbA1c), FinnGen (FinnGen T2D / UK Biobank HbA1c, since
     FinnGen has no HbA1c analysis) and UK Biobank (phecode 250.2 / HbA1c), with SE = SE(T2D) / |HbA1c beta|; the
     inverse-variance pooled value for the red-cell calibrators (HK1, SPTA1, ANK1) and the z statistic of rs7679687
     against it.
  4. Illustration (an assumption-driven model, not data): with HbA1c normally distributed, genotype classes in
     Hardy-Weinberg proportions shifted by 0, b and 2b SD (b = MVP HbA1c beta, frequency from MVP), and a threshold
     placed so that a fraction q of everyone is above it, the excess per 100,000 people above the threshold relative
     to a population without the allele, at q = 6% (and 12% as sensitivity).
  5. Carrier frequency 1 - (1 - f)^2 at the MVP and UK Biobank allele frequencies.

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

MVP, FG, PAN, MAG = "MVP European ancestry", "FinnGen", "UK Biobank European ancestry", "MAGIC European ancestry"
GYPB, LEAD = "rs7679687", "rs13134327"
GLY = ["rs10830963", "rs7903146", "rs4607517"]
RBC = ["rs17476364", "rs857691", "rs4737009"]
IRON = ["rs855791", "rs1800562"]
ALL = [GYPB, LEAD, "rs113373052"] + RBC + IRON + GLY


def g(cohort, trait, variant):
    m = L[(L.cohort == cohort) & (L.trait == trait) & (L.variant == variant)]
    if len(m) != 1:
        raise RuntimeError(f"{len(m)} rows for {cohort} {trait} {variant}")
    return m.iloc[0]


T = {}

# 1. MVP glucose against HbA1c
T["mvp_glucose_per_hba1c"] = {v: g(MVP, "glucose", v).beta / g(MVP, "HbA1c", v).beta for v in ALL}
H, G = g(MVP, "HbA1c", GYPB), g(MVP, "glucose", GYPB)
T["mvp_glucose_ratio_ci"] = sorted([G.ci_lo / H.beta, G.ci_hi / H.beta])

# 2. MAGIC fasting glucose against HbA1c
mag = {}
for v in ALL:
    h, f = g(MAG, "HbA1c", v), g(MAG, "fasting_glucose", v)
    if h.beta <= 0:
        raise RuntimeError(f"{v}: MAGIC HbA1c beta {h.beta} is not positive for the named allele")
    r = f.beta / h.beta
    se = abs(r) * math.sqrt((f.se / f.beta) ** 2 + (h.se / h.beta) ** 2)
    mag[v] = dict(ratio=r, se=se, ci=[r - 1.959964 * se, r + 1.959964 * se])
T["magic_fg_per_hba1c"] = mag
gly = [mag[v]["ratio"] for v in GLY]
rbc = [mag[v]["ratio"] for v in RBC]
T["magic_glycaemic_range"] = [min(gly), max(gly)]
T["magic_red_cell_range"] = [min(rbc), max(rbc)]
T["magic_implied_glycaemic_share"] = [mag[GYPB]["ratio"] / max(gly), mag[GYPB]["ratio"] / min(gly)]
# the published lead, whose MAGIC rows cover more participants than rs7679687's
T["magic_implied_glycaemic_share_lead"] = [mag[LEAD]["ratio"] / max(gly), mag[LEAD]["ratio"] / min(gly)]
# the same share at the upper 95% confidence limit of the allele's ratio, against the lowest glycemic ratio
T["magic_glycaemic_share_upper"] = {v: mag[v]["ci"][1] / min(gly) for v in (GYPB, LEAD)}


# 3. T2D per SD HbA1c
def per_sd(cohort_t2d, trait_t2d, cohort_h, v):
    d, h = g(cohort_t2d, trait_t2d, v), g(cohort_h, "HbA1c", v)
    return d.beta / h.beta, d.se / abs(h.beta)


sets = {"MVP": (MVP, "T2D_250.2", MVP), "FinnGen": (FG, "T2D", PAN), "UK Biobank": (PAN, "T2D_250.2", PAN)}
per = {}
for name, (ct, tt, ch) in sets.items():
    vals = {v: dict(zip(("ratio", "se"), per_sd(ct, tt, ch, v))) for v in ALL}
    est = np.array([vals[v]["ratio"] for v in RBC])
    se = np.array([vals[v]["se"] for v in RBC])
    w = 1 / se ** 2
    m, s = float((w * est).sum() / w.sum()), float(w.sum() ** -0.5)
    z = (vals[GYPB]["ratio"] - m) / math.sqrt(vals[GYPB]["se"] ** 2 + s ** 2)
    # share of the pooled weight carried by each red-cell variant, and the allele against each one alone
    wts = {v: float(wi / w.sum()) for v, wi in zip(RBC, w)}
    z_each = {v: (vals[GYPB]["ratio"] - vals[v]["ratio"]) / math.sqrt(vals[GYPB]["se"] ** 2 + vals[v]["se"] ** 2)
              for v in RBC}
    per[name] = dict(variants=vals, red_cell_pooled=dict(ratio=m, se=s, ci=[m - 1.959964 * s, m + 1.959964 * s]),
                     red_cell_weights=wts, gypb_vs_each_red_cell_z=z_each,
                     gypb_vs_red_cell_z=z, gypb_vs_red_cell_p=float(2 * stats.norm.sf(abs(z))),
                     glycaemic_range=[min(vals[v]["ratio"] for v in GLY), max(vals[v]["ratio"] for v in GLY)])
T["t2d_per_sd_hba1c"] = per


# 4. illustration
def reclass(beta, af, q):
    gw = [(1 - af) ** 2, 2 * af * (1 - af), af ** 2]
    t = optimize.brentq(lambda t: sum(wk * stats.norm.sf(t - k * beta) for k, wk in enumerate(gw)) - q, -10, 10)
    fr = [stats.norm.sf(t - k * beta) for k in range(3)]
    return dict(threshold=t, frac_noncarrier=fr[0], frac_het=fr[1], frac_hom=fr[2], excess_per_100k=(q - fr[0]) * 1e5)


af = float(H.allele_freq)
T["illustration"] = {f"q{int(q * 100)}": reclass(float(H.beta), af, q) for q in (0.06, 0.12)}

# 5. carrier frequency
T["carrier_freq"] = {"MVP": 1 - (1 - af) ** 2, "UK Biobank": 1 - (1 - float(g(PAN, "HbA1c", GYPB).allele_freq)) ** 2}

(RES / "tests.json").write_text(json.dumps(T, indent=1, sort_keys=True))
print(json.dumps(T, indent=1, sort_keys=True))
