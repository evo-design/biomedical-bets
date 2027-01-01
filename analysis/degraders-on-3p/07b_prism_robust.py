#!/usr/bin/env python3
"""Robustness checks for the ARV-825 / CRBN association in PRISM (uses the per-line tables prism_arv825_lines.tsv from
07_prism.py and depmap_lines.tsv from 05_depmap.py, both in DATA/degraders-on-3p/intermediate/). Lineage fixed effects throughout.
  1. solid tumour lines only
  2. per-lineage Spearman correlations (lineages with >= 20 lines)
  3. joint model with CRBN and VHL mRNA (both 3p genes, correlated through 3p dosage)
  4. continuous 3p copy number
  5. does CRBN mRNA account for the 3p effect? (loss3p with and without z_CRBN)
  6. viability difference between 3p-loss and 3p-intact lines expressed as a fold change
Outputs: results/prism_robust.json, results/prism_by_lineage.tsv
"""
import json, os
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results"
INT = DATA / "degraders-on-3p" / "intermediate"
a = pd.read_csv(f"{INT}/prism_arv825_lines.tsv", sep="\t", index_col=0)
L = pd.read_csv(f"{INT}/depmap_lines.tsv", sep="\t", index_col=0)
d = a.join(L[["rna_VHL", "rna_DCAF1", "ccrcc", "vhl_mut"]], how="left")
d = d.rename(columns={"ARV-825": "ARV"})
for g in ["CRBN", "VHL", "DCAF1"]:
    d[f"z_{g}"] = (d[f"rna_{g}"] - d[f"rna_{g}"].mean()) / d[f"rna_{g}"].std()
d["loss3p"] = np.where(d.status == "loss", 1.0, np.where(d.status == "intact", 0.0, np.nan))
d["l2cn3p"] = np.log2(d.cn3p)
HEME = {"Myeloid", "Lymphoid"}


def fit(df, formula, term):
    cols = [c for c in ["ARV", "lineage", "z_CRBN", "z_VHL", "z_DCAF1", "loss3p", "l2cn3p", "BETi_score"] if c in formula]
    x = df[cols].dropna().reset_index(drop=True)
    x.index = x.index.astype(object)
    x["lineage"] = x.lineage.astype(object)
    f = smf.ols(formula, data=x).fit()
    ci = f.conf_int().loc[term]
    return {"beta": round(float(f.params[term]), 3), "ci": [round(float(ci[0]), 3), round(float(ci[1]), 3)],
            "p": float(f"{f.pvalues[term]:.2e}"), "n": int(len(x))}


out = {}
solid = d[~d.lineage.isin(HEME)]
out["solid_z_CRBN"] = fit(solid, "ARV ~ z_CRBN + C(lineage)", "z_CRBN")
out["solid_z_CRBN_BETi"] = fit(solid, "ARV ~ z_CRBN + BETi_score + C(lineage)", "z_CRBN")
out["solid_loss3p"] = fit(solid, "ARV ~ loss3p + C(lineage)", "loss3p")
out["solid_loss3p_BETi"] = fit(solid, "ARV ~ loss3p + BETi_score + C(lineage)", "loss3p")
out["joint_CRBN"] = fit(d, "ARV ~ z_CRBN + z_VHL + BETi_score + C(lineage)", "z_CRBN")
out["joint_VHL"] = fit(d, "ARV ~ z_CRBN + z_VHL + BETi_score + C(lineage)", "z_VHL")
out["l2cn3p_BETi"] = fit(d, "ARV ~ l2cn3p + BETi_score + C(lineage)", "l2cn3p")
out["loss3p_BETi"] = fit(d, "ARV ~ loss3p + BETi_score + C(lineage)", "loss3p")
out["loss3p_BETi_plus_CRBN"] = fit(d, "ARV ~ loss3p + z_CRBN + BETi_score + C(lineage)", "loss3p")
out["loss3p_BETi_plus_CRBN_crbnterm"] = fit(d, "ARV ~ loss3p + z_CRBN + BETi_score + C(lineage)", "z_CRBN")
# share of the 3p effect taken up by CRBN mRNA: both models on the same lines (those with CRBN mRNA), unrounded betas
xs = d.dropna(subset=["z_CRBN"])
_b0 = smf.ols("ARV ~ loss3p + BETi_score + C(lineage)", data=xs[["ARV", "loss3p", "BETi_score", "lineage"]].dropna()
              .reset_index(drop=True).astype({"lineage": object})).fit().params["loss3p"]
_b1 = smf.ols("ARV ~ loss3p + z_CRBN + BETi_score + C(lineage)", data=xs[["ARV", "loss3p", "z_CRBN", "BETi_score", "lineage"]]
              .dropna().reset_index(drop=True).astype({"lineage": object})).fit().params["loss3p"]
out["loss3p_BETi_crbn_lines"] = fit(xs, "ARV ~ loss3p + BETi_score + C(lineage)", "loss3p")
out["crbn_attenuation_of_3p_effect_pct"] = round(float(100 * (1 - _b1 / _b0)), 1)
out["heme_z_CRBN"] = fit(d[d.lineage.isin(HEME)], "ARV ~ z_CRBN + C(lineage)", "z_CRBN")

# per-lineage
rows = []
for lin, x in d.dropna(subset=["ARV", "rna_CRBN"]).groupby("lineage"):
    if len(x) >= 20:
        r, p = spearmanr(x.ARV, x.rna_CRBN)
        rows.append({"lineage": lin, "n": len(x), "rho": r, "p": p})
bl = pd.DataFrame(rows).sort_values("rho")
bl.to_csv(f"{RES}/prism_by_lineage.tsv", sep="\t", index=False)
out["lineages_tested"] = int(len(bl))
out["lineages_negative_rho"] = int((bl.rho < 0).sum())
out["lineages_negative_rho_p05"] = int(((bl.rho < 0) & (bl.p < 0.05)).sum())

# loss vs intact raw medians (within lineages, via lineage-adjusted residual means)
x = d.dropna(subset=["ARV", "loss3p"]).copy()
x["res"] = x.ARV - x.groupby("lineage").ARV.transform("mean")
out["median_lfc_loss"] = round(float(x.loc[x.loss3p == 1, "ARV"].median()), 3)
out["median_lfc_intact"] = round(float(x.loc[x.loss3p == 0, "ARV"].median()), 3)
out["n_loss"] = int((x.loss3p == 1).sum())
out["n_intact"] = int((x.loss3p == 0).sum())
b = fit(d, "ARV ~ loss3p + C(lineage)", "loss3p")["beta"]
out["loss3p_fold_more_viable"] = round(float(2 ** b), 2)
bb = out["loss3p_BETi"]["beta"]
out["loss3p_BETi_fold_more_viable"] = round(float(2 ** bb), 2)
# CRBN mRNA difference in the same PRISM lines
out["crbn_rna_corr_vhl_rna"] = round(float(d[["rna_CRBN", "rna_VHL"]].dropna().corr().iloc[0, 1]), 3)
json.dump(out, open(f"{RES}/prism_robust.json", "w"), indent=1)
print(json.dumps(out, indent=1))
print(bl.round(3).to_string(index=False))
