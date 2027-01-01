#!/usr/bin/env python3
"""Does the THBS3 shift in bioimpedance body composition exceed what its effect on height predicts?

Shorter stature itself moves bioimpedance indices, because fat-free mass is estimated from height squared over
impedance. Reference set: the 207 height genes of Kosmicki et al. 2026 (Table S4) present in the Genebass pLoF
gene results, with expected pLoF allele count (2 x CAF x n) of at least 100 and keep_gene_burden, excluding THBS3.
Across these genes we regress the signed burden z of each body-composition trait on the signed burden z of height
(ordinary least squares; the same with per-unit burden betas as a secondary view) and express THBS3's deviation from the line as a standardised residual (divided by the
prediction SE for a new point). Writes results/stature_genes.tsv and results/stature.json.
"""
import json

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

from common import GB, GENE, KOS, MANHATTAN, RES, load_json, phenotypes, signed_z

RES.mkdir(exist_ok=True)
wb = openpyxl.load_workbook(KOS, read_only=True)
s4 = list(wb["Table S4"].iter_rows(values_only=True))
h = next(i for i, r in enumerate(s4[:5]) if r and "Gene symbol" in [str(x) for x in r])
cols = [str(x) for x in s4[h]]
kos = pd.DataFrame([r for r in s4[h + 1:] if r and r[0]], columns=cols)
ens_col = "Ensembl ID"

df = None
for k, a in MANHATTAN.items():
    m = pd.DataFrame(load_json(GB / "manhattan" / f"{a}.json"))
    m = m[["gene_id", "gene_symbol", "BETA_Burden", "Pvalue_Burden"]].rename(
        columns={"BETA_Burden": f"b_{k}", "Pvalue_Burden": f"p_{k}"})
    m[f"z_{k}"] = signed_z(m[f"b_{k}"], m[f"p_{k}"])
    df = m if df is None else df.merge(m.drop(columns="gene_symbol"), on="gene_id", how="outer")
ph = phenotypes()
n_h = int(ph.loc[ph.analysis_id == MANHATTAN["height"], "n_cases"].iloc[0])
gq = pd.DataFrame(load_json(GB / "geneqc_pLoF.json"))
df = df.merge(gq[["gene_id", "CAF", "keep_gene_burden"]], on="gene_id", how="left")
df["expected_ac_height"] = 2 * df.CAF * n_h          # alleles: two per person

ref_all = df[df.gene_id.isin(kos[ens_col])]
# CAF below 5% keeps the reference to rare pLoF burdens (it drops CTU2, whose Genebass pLoF CAF is about 0.75)
ref = ref_all[(ref_all.expected_ac_height >= 100) & (ref_all.CAF < 0.05) & (ref_all.keep_gene_burden == True)  # noqa: E712
              & (ref_all.gene_symbol != GENE)].dropna(subset=[f"z_{k}" for k in MANHATTAN])
thbs3 = df[df.gene_symbol == GENE].iloc[0]
out = dict(n_kosmicki_genes=int(len(kos)), n_in_genebass=int(len(ref_all)), n_reference=int(len(ref)),
           thbs3_expected_ac_height=float(thbs3.expected_ac_height),
           thbs3_z={k: float(thbs3[f"z_{k}"]) for k in MANHATTAN})
fits = {}
for kind in ("z", "b"):          # signed burden z (primary) and per-unit burden beta (secondary)
    for k in ("FFMIadjBMI_F", "FFMIadjBMI", "BFPadjBMI", "BFPadjBMI_F"):
        x, y = ref[f"{kind}_height"].to_numpy(float), ref[f"{kind}_{k}"].to_numpy(float)
        sl, ic, r, p, _ = stats.linregress(x, y)
        res = y - (ic + sl * x)
        rsd = res.std(ddof=2)
        n = len(x)
        x0 = float(thbs3[f"{kind}_height"])
        pred = ic + sl * x0
        pse = rsd * np.sqrt(1 + 1 / n + (x0 - x.mean()) ** 2 / ((x - x.mean()) ** 2).sum())
        std_res = (float(thbs3[f"{kind}_{k}"]) - pred) / pse
        # the claim's direction: fat-free indices up, fat indices down
        claimed = 1 if k.startswith("FFMI") else -1
        # each reference gene's residual over its own prediction standard error (its own leverage)
        pse_ref = rsd * np.sqrt(1 + 1 / n + (x - x.mean()) ** 2 / ((x - x.mean()) ** 2).sum())
        n_more = int((claimed * (res / pse_ref) >= claimed * std_res).sum())
        key = k if kind == "z" else f"{k}_beta"
        fits[key] = dict(slope=sl, intercept=ic, r=r, p_slope=p, resid_sd=rsd, thbs3_observed=float(thbs3[f"{kind}_{k}"]),
                         thbs3_predicted=pred, pred_se=pse, std_residual=std_res, n_reference_more_extreme=n_more,
                         max_abs_reference=float(np.abs(y).max()))
        print(f"{key:18s} slope {sl:+.3g} r {r:+.2f} p {p:.2g}; THBS3 {thbs3[f'{kind}_{k}']:+.4g} predicted {pred:+.4g}; "
              f"standardised residual {std_res:+.2f}; reference genes as extreme {n_more}")
out["fits"] = fits
ref_out = ref[["gene_symbol", "gene_id", "expected_ac_height"] + [f"z_{k}" for k in MANHATTAN]].copy()
ref_out["set"] = "reference"
th = pd.DataFrame([thbs3[["gene_symbol", "gene_id", "expected_ac_height"] + [f"z_{k}" for k in MANHATTAN]]])
th["set"] = "THBS3"
pd.concat([ref_out, th]).sort_values("gene_symbol").to_csv(RES / "stature_genes.tsv", sep="\t", index=False,
                                                          float_format="%.6g")
json.dump(out, open(RES / "stature.json", "w"), indent=1, sort_keys=True)
print(f"reference genes: {len(ref)} of {len(kos)} (in Genebass {len(ref_all)})")
