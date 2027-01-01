"""Gene-level RNA beside LTR10F copies: colonocytes against tumour epithelium (step 08b; primary RNA tests R1-R3).

Public raw reads with cell barcodes are not available for these cohorts, so LTR10F-derived reads cannot be assigned to
cells here. These tests ask whether the nearest genes of accessible copies follow the copies' accessibility. Inputs:
the pseudobulks of step 08a, results/copy_table.tsv and the shuffled-interval accessibility table of step 07.

Writes results/rna_genes.tsv (nearest genes of LTR10F copies), results/rna_tests.tsv and results/numbers_08.json.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ltrlib import BASE, RES, stable_rng

NUM = json.load(open(RES / "numbers_08a.json"))
pb = pd.read_csv(BASE / "rna_pseudobulk.tsv.gz", sep="\t", index_col=0)
eb = pb[[c for c in pb.columns if c.startswith("becker_")]].rename(columns=lambda c: c[len("becker_"):]).dropna()
ep = pb[[c for c in pb.columns if c.startswith("pelka_")]].rename(columns=lambda c: c[len("pelka_"):]).dropna()

# ---------------------------------------------------------------- tests
ct = pd.read_csv(RES / "copy_table.tsv", sep="\t")
sh = pd.read_csv(BASE / "shuffle_access.tsv.gz", sep="\t")
rows = []


def attach(df):
    d = df.copy()
    d["nearest_gene"] = d.nearest_gene.fillna("")
    for tag, e in (("becker", eb), ("pelka", ep)):
        ok = d.nearest_gene.isin(e.index)
        for col in e.columns:
            d[f"{tag}_{col}"] = np.where(ok, e[col].reindex(d.nearest_gene).to_numpy(), np.nan)
        d[f"{tag}_lfc_T_vs_col"] = d[f"{tag}_log2cpm_tumour"] - d[f"{tag}_log2cpm_colonocyte"]
    return d


ctF = attach(ct[ct.subfamily == "LTR10F"])
shF = attach(sh[sh.subfamily == "LTR10F"])
ctF[["copy_id", "nearest_gene", "nearest_gene_dist", "open_N_col", "open_T", "bias_T_vs_Ncol", "becker_cpm_colonocyte",
     "becker_cpm_tumour", "becker_lfc_T_vs_col", "pelka_cpm_colonocyte", "pelka_cpm_tumour",
     "pelka_lfc_T_vs_col"]].sort_values("copy_id").to_csv(RES / "rna_genes.tsv", sep="\t", index=False,
                                                         float_format="%.5g")


# R1: share of colonocyte-open copies whose nearest gene is expressed in colonocytes
def frac_expr(d, col="becker_cpm_colonocyte"):
    d = d[d.nearest_gene != ""]
    v = d[col].dropna()
    return float((v >= 10).mean()) if len(v) else np.nan, int(len(v))


for label, d in (("LTR10F_open_Ncol", ctF[ctF.open_N_col]), ("LTR10F_closed_Ncol", ctF[~ctF.open_N_col]),
                 ("shuffled_all", shF), ("shuffled_open_Ncol", shF[shF.open_N_col])):
    for tag in ("becker", "pelka"):
        f, n = frac_expr(d, f"{tag}_cpm_colonocyte")
        rows.append(dict(test="R1", set=label, data=tag, value=f, n=n))
        NUM[f"R1_{tag}_{label}_frac"], NUM[f"R1_{tag}_{label}_n"] = f, n


# R2: Spearman between accessibility bias and nearest-gene expression bias, copies open in either population
def boot_spearman(x, y, name, B=2000):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    r = spearmanr(x, y)[0]
    rng = stable_rng("R2", name)
    reps = np.array([spearmanr(x[i], y[i])[0] for i in (rng.integers(0, len(x), len(x)) for _ in range(B))])
    lo, hi = np.nanpercentile(reps, [2.5, 97.5])
    return float(r), float(lo), float(hi), int(len(x))


for label, d in (("LTR10F_open_either", ctF[ctF.open_N_col | ctF.open_T]),
                 ("shuffled_open_either", shF[shF.open_N_col | shF.open_T])):
    for tag in ("becker", "pelka"):
        r, lo, hi, n = boot_spearman(d.bias_T_vs_Ncol.to_numpy(), d[f"{tag}_lfc_T_vs_col"].to_numpy(), f"{label}|{tag}")
        rows.append(dict(test="R2", set=label, data=tag, value=r, lo=lo, hi=hi, n=n))
        NUM[f"R2_{tag}_{label}_rho"], NUM[f"R2_{tag}_{label}_lo"] = r, lo
        NUM[f"R2_{tag}_{label}_hi"], NUM[f"R2_{tag}_{label}_n"] = hi, n

# R3: ATG12 and XRCC4
for gname in ("ATG12", "XRCC4"):
    for tag, e in (("becker", eb), ("pelka", ep)):
        for k in ("colonocyte", "tumour"):
            v = float(e.loc[gname, f"cpm_{k}"])
            rows.append(dict(test="R3", set=gname, data=f"{tag}_{k}", value=v))
            NUM[f"R3_{gname}_{tag}_cpm_{k}"] = v
        NUM[f"R3_{gname}_{tag}_lfc_T_vs_col"] = float(e.loc[gname, "log2cpm_tumour"] - e.loc[gname, "log2cpm_colonocyte"])

# positive control: colonocyte markers higher in colonocytes than tumour epithelium in both datasets
MARK = ["CA1", "CA2", "CA4", "SLC26A3", "SLC26A2", "AQP8", "CEACAM7", "GUCA2A", "GUCA2B", "KRT20"]
for tag, e in (("becker", eb), ("pelka", ep)):
    m = e.reindex(MARK)
    NUM[f"rna_markers_{tag}_n_higher_in_colonocytes"] = int((m.log2cpm_colonocyte > m.log2cpm_tumour).sum())
pd.DataFrame(rows).to_csv(RES / "rna_tests.tsv", sep="\t", index=False, float_format="%.5g")
json.dump(NUM, open(RES / "numbers_08.json", "w"), indent=1, sort_keys=True)
print(json.dumps(NUM, indent=1, sort_keys=True), flush=True)
