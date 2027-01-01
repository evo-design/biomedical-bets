#!/usr/bin/env python3
"""ARHGAP36 in two independent biopsy cohorts of human vastus lateralis.
  GSE167186: young, old, and sarcopenic adults (bulk RNA-seq; physical performance measures).
  GSE164471: GESTALT, healthy adults aged 22 to 83.
CPM = counts / library size * 1e6 over all genes in each count table.
Outputs: results/gse167186_summary.tsv, results/gse167186_samples.tsv, results/gestalt_summary.tsv,
results/gestalt_samples.tsv."""
import gzip
import re

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

from common import DL, RES


def series_matrix(fn):
    recs = None
    for line in gzip.open(fn, "rt"):
        f = [v.strip('"') for v in line.rstrip("\n").split("\t")]
        if f[0] == "!Sample_title":
            recs = [{"title": t} for t in f[1:]]
        elif f[0] == "!Sample_characteristics_ch1" and recs is not None:
            for i, v in enumerate(f[1:]):
                if ": " in v:
                    k, val = v.split(": ", 1)
                    recs[i][k] = val
        elif f[0] == "!Sample_description" and recs is not None:
            for i, v in enumerate(f[1:]):
                recs[i]["desc"] = (recs[i].get("desc", "") + " | " + v).strip(" |")
    return pd.DataFrame(recs)


def partial_spearman(x, y, z):
    """Spearman correlation of x and y after removing the rank of z from both."""
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    Z = np.column_stack([np.ones(len(z)), stats.rankdata(z)])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return stats.pearsonr(ex, ey)


# ---------------------------------------------------------------- GSE167186
B = DL / "gse167186"
cnt = pd.read_csv(B / "GSE167186_counts.csv.gz", index_col=0)
if cnt.index.duplicated().any():
    raise SystemExit("duplicated gene symbols in GSE167186 counts")
md = pd.concat([series_matrix(B / "GSE167186-GPL20301_series_matrix.txt.gz"),
                series_matrix(B / "GSE167186-GPL24676_series_matrix.txt.gz")], ignore_index=True)
bulk = md[md.desc.str.contains("Bulk") & md.title.isin(cnt.columns)].set_index("title").sort_index()
for c in ["age", "sppb", "grip strength (kg)"]:
    bulk[c] = pd.to_numeric(bulk[c], errors="coerce")
cpm = cnt[bulk.index] / cnt[bulk.index].sum() * 1e6
v = cpm.loc["ARHGAP36"]
g = bulk.group
Y, O, S = v[g == "Young Healthy"], v[g == "Old Healthy"], v[g == "Sarcopenia"]
olds = g.isin(["Old Healthy", "Sarcopenia"])
res = {"n_bulk": len(bulk), "n_young": len(Y), "n_old": len(O), "n_sarc": len(S),
       "n_unclassified": int((~g.isin(["Young Healthy", "Old Healthy", "Sarcopenia"])).sum()),
       "age_min_young": bulk.age[g == "Young Healthy"].min(), "age_max_young": bulk.age[g == "Young Healthy"].max(),
       "age_min_old": bulk.age[olds].min(), "age_max_old": bulk.age[olds].max(),
       "median_cpm_young": Y.median(), "median_cpm_old": O.median(), "median_cpm_sarc": S.median(),
       "p_old_gt_young_1s": stats.mannwhitneyu(O, Y, alternative="greater").pvalue,
       "p_sarc_vs_old_2s": stats.mannwhitneyu(S, O, alternative="two-sided").pvalue}
ok = bulk.age.notna()
res["rho_age_all"], res["p_age_all"] = stats.spearmanr(bulk.age[ok], v[ok])
res["n_age_all"] = int(ok.sum())
k = olds & bulk.age.notna()
res["rho_age_within_old"], res["p_age_within_old"] = stats.spearmanr(bulk.age[k], v[k])
res["n_age_within_old"] = int(k.sum())
for c, tag in [("sppb", "sppb"), ("grip strength (kg)", "grip")]:
    ok = bulk[c].notna()
    res[f"rho_{tag}_all"], res[f"p_{tag}_all"] = stats.spearmanr(bulk[c][ok], v[ok])
    res[f"n_{tag}_all"] = int(ok.sum())
    k = ok & olds
    res[f"rho_{tag}_within_old"], res[f"p_{tag}_within_old"] = stats.spearmanr(bulk[c][k], v[k])
    res[f"n_{tag}_within_old"] = int(k.sum())
    k = k & bulk.age.notna()
    r, p = partial_spearman(v[k].values, bulk[c][k].values, bulk.age[k].values)
    res[f"rho_{tag}_within_old_age_adj"], res[f"p_{tag}_within_old_age_adj"] = r, p
pd.Series(res).to_csv(RES / "gse167186_summary.tsv", sep="\t", header=["value"], float_format="%.6g")
pd.DataFrame({"group": g, "age": bulk.age, "cpm": v}).to_csv(RES / "gse167186_samples.tsv", sep="\t",
                                                            float_format="%.6g")
print(pd.Series(res).to_string())

# ---------------------------------------------------------------- GSE164471 (GESTALT)
B = DL / "gse164471"
c = pd.read_csv(B / "GSE164471_GESTALT_Muscle_ENSG_counts_annotated.csv.gz", index_col=0)
cols = [x for x in c.columns if x.endswith("_COUNT")]
sym = c["HG19en82 Gene Name"].astype(str)
cnt = c[cols].astype(float)
s = pd.DataFrame(index=cols)
s["age"] = [int(re.search(r"AGE(\d+)_", x).group(1)) for x in cols]
s["sex"] = [re.search(r"AGE\d+_([MF])_", x).group(1) for x in cols]
lib = cnt.sum()


def gene_cpm(symbol):
    ids = sym.index[sym == symbol]
    if len(ids) != 1:
        raise SystemExit(f"{symbol}: {len(ids)} rows in the GESTALT table")
    return cnt.loc[ids[0]] / lib * 1e6


s["cpm"] = gene_cpm("ARHGAP36")
s["l"] = np.log2(s.cpm + 1)
s["female"] = (s.sex == "F").astype(float)
res = {"n": len(s), "age_min": s.age.min(), "age_max": s.age.max()}
res["rho_age"], res["p_age"] = stats.spearmanr(s.age, s.cpm)
m = smf.ols("l ~ age + female", data=s.reset_index(drop=True)).fit(cov_type="HC3")
res["ols_fc_75v25"], res["ols_p"] = 2 ** (50 * m.params["age"]), m.pvalues["age"]
young, old = s.age < 40, s.age >= 65
res.update({"n_lt40": int(young.sum()), "n_ge65": int(old.sum()), "median_cpm_lt40": s.cpm[young].median(),
            "median_cpm_ge65": s.cpm[old].median(),
            "p_ge65_gt_lt40_1s": stats.mannwhitneyu(s.cpm[old], s.cpm[young], alternative="greater").pvalue})
for gname in ["MYH8", "CDKN1A"]:
    res[f"rho_age_{gname}"], res[f"p_age_{gname}"] = stats.spearmanr(s.age, gene_cpm(gname))
pd.Series(res).to_csv(RES / "gestalt_summary.tsv", sep="\t", header=["value"], float_format="%.6g")
s[["age", "sex", "cpm"]].sort_index().to_csv(RES / "gestalt_samples.tsv", sep="\t", float_format="%.6g")
print(pd.Series(res).to_string())
