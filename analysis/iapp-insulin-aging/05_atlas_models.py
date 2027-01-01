"""Single-cell islet atlas (48 donors): IAPP relative to INS in beta-cell pseudobulk against donor age.

Reads results/atlas_pseudobulk.tsv and results/atlas_donors.tsv (from 03_atlas_pseudobulk.py). Beta cells
("type B pancreatic cell"), donors with at least 10 beta cells and age 18 or more. log2 CPM with a pseudocount of 0.5
UMI; OLS of the IAPP - INS difference on age (decade), sex, and disease (normal, prediabetes, type 2 diabetes), then
with procurement center added (donors without a center label form their own category), and in donors without type 2
diabetes. Controls in the base model: CDKN2A (log2 CPM) against age, and PCSK1, G6PC2, SLC30A8, and ABCC8 relative
to INS. HC3 standard errors, t reference with residual degrees of freedom. Writes results/atlas_models.tsv.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from scipy.stats import t as T

A = Path(__file__).resolve().parent
RES = A / "results"
pb = pd.read_csv(RES / "atlas_pseudobulk.tsv", sep="\t")
don = pd.read_csv(RES / "atlas_donors.tsv", sep="\t", index_col=0)
b = pb[pb.cell_type == "type B pancreatic cell"].join(don, on="donor_id")
b = b[(b.cells >= 10) & (b.age >= 18)].copy()
print("beta-cell pseudobulk donors", len(b), "age", b.age.min(), b.age.max(), "centers", b.center.value_counts().to_dict())


def cpm(g):
    return np.log2((b[g] + 0.5) / b.umi * 1e6)


b["IAPP_INS"] = cpm("IAPP") - cpm("INS")
b["IAPP_PCSK1"] = cpm("IAPP") - cpm("PCSK1")
rows = []


def fit(label, feat, y, X):
    Xm = add_constant(X.astype(float))
    r = OLS(np.asarray(y, float), Xm.values).fit(cov_type="HC3")
    i = list(Xm.columns).index("age10")
    be, se, df = r.params[i], r.bse[i], r.df_resid
    q = T.ppf(0.975, df)
    p = 2 * T.sf(abs(be / se), df)
    rows.append(dict(model=label, feature=feat, n=len(y), beta_per_decade=be, se=se, ci_lo=be - q * se,
                     ci_hi=be + q * se, p=p))
    print(f"{label:10s} {feat:11s} n={len(y)} beta={be:+.4f} se={se:.4f} p={p:.3g}")


base = pd.DataFrame({"age10": b.age / 10, "male": (b.sex == "male").astype(float)}).join(
    pd.get_dummies(b.disease, prefix="d", drop_first=True).astype(float))
cen = base.join(pd.get_dummies(b.center, prefix="c", drop_first=True).astype(float))
for feat in ["IAPP_INS", "IAPP_PCSK1"]:
    fit("base", feat, b[feat], base)
    fit("center", feat, b[feat], cen)
nd = b.disease != "type 2 diabetes mellitus"
Xnd = base[nd].loc[:, base[nd].std() > 0]
fit("no_t2d", "IAPP_INS", b.IAPP_INS[nd], Xnd)
fit("base", "CDKN2A", cpm("CDKN2A"), base)  # positive control
for g in ["PCSK1", "G6PC2", "SLC30A8", "ABCC8"]:  # negative controls
    fit("base", g + "_INS", cpm(g) - cpm("INS"), base)
pd.DataFrame(rows).to_csv(RES / "atlas_models.tsv", sep="\t", index=False, float_format="%.10g")
pd.DataFrame({"age": b.age.values, "center_known": (b.center != "unknown").astype(int).values,
              "log2_IAPP_INS": b.IAPP_INS.values}).sort_values("age", kind="stable").to_csv(RES / "atlas_donors_ratio.tsv", sep="\t",
                                                                           index=False, float_format="%.6f")
