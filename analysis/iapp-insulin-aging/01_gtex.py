"""GTEx v8 pancreas: change per decade of age in IAPP relative to INS and to other beta-cell transcripts.

Inputs ($BB_DATA/iapp-insulin-aging/gtex/): per-tissue gene TPM for pancreas, sample attributes, donor phenotypes.
Model: ordinary least squares of log2(TPM + 1) differences on age in decades (the lower bound of GTEx's 10-year age
bin divided by 10), sex, RIN, ischemic time, and Hardy death scale (1 merged into 2 and 3 into 4),
with HC3 standard errors and P values and 95% intervals from the t distribution with the residual degrees of freedom.
Sensitivity models add procurement center (B1) and expression batch year, or keep ages 30-69, or leave out the
samples with almost no INS RNA (log2(TPM + 1) below 4, i.e. below 15 TPM), likely sampled without islets.
Writes
  results/gtex_models.tsv   model, feature, n, beta_per_decade, se, ci_lo, ci_hi, p
  results/gtex_donors.tsv   one row per sample: age bin, sex, log2 IAPP/INS and other ratios
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from scipy.stats import t as T

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
D = Path(os.environ.get("BB_DATA", "data")) / "iapp-insulin-aging" / "gtex"

tpm = pd.read_csv(D / "gene_tpm_2017-06-05_v8_pancreas.gct.gz", sep="\t", skiprows=2)
expr = tpm.drop(columns=["id", "Name"]).groupby("Description").sum().T  # samples x symbols (duplicates summed)
sam = pd.read_csv(D / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False).set_index("SAMPID")
sub = pd.read_csv(D / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t").set_index("SUBJID")
if not set(expr.index) <= set(sam.index):
    raise RuntimeError("TPM samples missing from the sample annotation")
if (sam.loc[expr.index, "SMTSD"] != "Pancreas").any():
    raise RuntimeError("non-pancreas sample in the pancreas TPM file")
m = sam.loc[expr.index, ["SMRIN", "SMTSISCH", "SMCENTER", "SMGEBTCHD"]].copy()
m["donor"] = ["-".join(s.split("-")[:2]) for s in m.index]
m = m.join(sub, on="donor")
m["age10"] = m.AGE.str[:2].astype(int) / 10
m = m.dropna(subset=["age10", "SEX", "DTHHRDY", "SMRIN", "SMTSISCH"])
if not m.donor.is_unique:
    raise RuntimeError("more than one pancreas sample per donor")
print("pancreas samples", len(expr), "with complete covariates", len(m))

L = np.log2(expr.loc[m.index] + 1)
hard = m.DTHHRDY.replace({1: 2, 3: 4}).astype(int)
X = pd.DataFrame({"age": m.age10, "male": (m.SEX == 1).astype(float), "rin": m.SMRIN, "isch": m.SMTSISCH})
X = X.join(pd.get_dummies(hard, prefix="h", drop_first=True).astype(float))
X = add_constant(X)

FEATS = {
    "IAPP/INS": L.IAPP - L.INS, "IAPP": L.IAPP, "INS": L.INS,
    "IAPP/PCSK1": L.IAPP - L.PCSK1, "IAPP/CPE": L.IAPP - L.CPE, "IAPP/CHGA": L.IAPP - L.CHGA,
    "PCSK1/INS": L.PCSK1 - L.INS, "G6PC2/INS": L.G6PC2 - L.INS, "SLC30A8/INS": L.SLC30A8 - L.INS,
    "ABCC8/INS": L.ABCC8 - L.INS,
}
rows = []


def fit(model, feat, y, Xm):
    r = OLS(y.values, Xm.values).fit(cov_type="HC3")
    i = list(Xm.columns).index("age")
    b, se, df = r.params[i], r.bse[i], r.df_resid
    p = 2 * T.sf(abs(b / se), df)
    q = T.ppf(0.975, df)
    rows.append(dict(model=model, feature=feat, n=len(y), beta_per_decade=b, se=se, ci_lo=b - q * se, ci_hi=b + q * se,
                     p=p))
    print(f"{model:12s} {feat:12s} n={len(y)} beta={b:+.4f} se={se:.4f} p={p:.3g}")


for k, y in FEATS.items():
    fit("base", k, y, X)
yr = m.SMGEBTCHD.str[-4:]
ok = yr.notna()
Xc = X.join(pd.DataFrame({"b1": (m.SMCENTER == "B1").astype(float)})).join(
    pd.get_dummies(yr, prefix="y", drop_first=True).astype(float))
for k in ["IAPP/INS", "IAPP/PCSK1"]:
    fit("center_year", k, FEATS[k][ok], Xc[ok])
mid = m.age10.between(3, 6)
for k in ["IAPP/INS", "IAPP/PCSK1"]:
    fit("ages_30_69", k, FEATS[k][mid], X[mid])
# in samples with almost no INS RNA the pseudocount sets the ratios, so leave them out (all other samples are far above)
isl = L.INS >= 4
for k in ["IAPP/INS", "IAPP", "INS"]:
    fit("ins_ge15tpm", k, FEATS[k][isl], X[isl])
fit("ins_ge15tpm_30_69", "IAPP/INS", FEATS["IAPP/INS"][isl & mid], X[isl & mid])
pd.DataFrame(rows).to_csv(RES / "gtex_models.tsv", sep="\t", index=False, float_format="%.10g")

out = pd.DataFrame({"age_bin": m.AGE, "male": (m.SEX == 1).astype(int)})
for k in ["IAPP/INS", "IAPP", "INS", "PCSK1/INS"]:
    out["log2_" + k.replace("/", "_")] = FEATS[k]
out.sort_values("age_bin", kind="stable").to_csv(RES / "gtex_donors.tsv", sep="\t", index=False, float_format="%.6f")
