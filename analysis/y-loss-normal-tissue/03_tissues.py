#!/usr/bin/env python3
"""The same Y-null estimate in other normal epithelia of men, as context for the oesophagus.

  Tabula Sapiens (CELLxGENE 53d208b0): 10x cells of the epithelial compartment, strata donor x tissue
  colon epithelium (CELLxGENE 5ce42b38): 10x cells from normal donors (Crohn disease samples excluded),
                                          strata donor x tissue site, pooled per donor

Writes results/tissues.tsv (one row per tissue and donor with at least MIN_INF informative cells, both nulls, and the
cell-type-matched estimate repeated with the authors' finer annotations: Tabula Sapiens free_annotation, colon Celltype),
results/tissues_all.tsv (every tissue and donor) and results/numbers_tissues.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402
from ynull import estimate, load, zero_table  # noqa: E402

R = HERE / "results"
R.mkdir(exist_ok=True)
C = DATA / "y-loss-normal-tissue" / "cells"
MIN_INF = 500
DEEP = 10   # deeply sequenced cells: at least 10 expected Y UMIs, the same threshold as in the esophagus
SEED = 20261224


def age_years(stage):
    m = re.match(r"(\d+)-year-old", stage)
    if m:
        return float(m.group(1))
    dec = {"third": 25, "fourth": 35, "fifth": 45, "sixth": 55, "seventh": 65, "eighth": 75}
    for k, v in dec.items():
        if stage.startswith(k + " decade"):
            return float(v)
    return float("nan")


def site(g, keys, info, fine):
    """Estimate with strata = keys (donor-level null) and the cell-type-matched one (keys + cell type, >= 100 cells),
    and, as a check, the same matched on the authors' finer annotation (column `fine`) in place of the cell type."""
    t = zero_table(g, keys, rng=np.random.default_rng(SEED))
    if len(t) == 0:
        return None
    e = estimate(t, seed=7)
    et = estimate(t, null="zt", seed=7)
    tm = zero_table(g, keys + ["cell_type"], min_cells=100)
    em = estimate(tm, seed=7)
    ei = estimate(tm, null="p0i", seed=7)   # stricter negative binomial null (ynull.py)
    td = zero_table(g, keys + ["cell_type"], min_cells=100, min_exp=DEEP)
    ef = estimate(zero_table(g, keys + [fine], min_cells=100), seed=7)
    return {**info, "n_fine_labels": int(g[fine].nunique()), "f_fine": ef["f"], "lo_fine": ef["lo"],
            "hi_fine": ef["hi"], "n_cells": len(g), **e, "f_thinned": et["f"], "lo_thinned": et["lo"], "hi_thinned": et["hi"],
            "n_inf_ct": em["n_inf"], "f_ct": em["f"], "lo_ct": em["lo"], "hi_ct": em["hi"],
            "f_ct_indep": ei["f"], "lo_ct_indep": ei["lo"], "hi_ct_indep": ei["hi"],
            "n_deep": len(td), "n_deep_zero": int(td.zy.sum()), "deep_expected_zero": float(td.p0.sum()),
            "deep_expected_zero_indep": float(td.p0i.sum())}


rows = []
num = {}
# ---------------- Tabula Sapiens
ts = load(C / "cells_tabula.tsv.gz")
ts = ts[ts.disease == "normal"]
male = ts[ts.sex == "male"]
female = ts[ts.sex == "female"]
for (tis, d), g in male.groupby(["tissue", "donor_id"], sort=True):
    r = site(g, ["donor_id"], {"dataset": "Tabula Sapiens", "tissue": tis, "donor": d,
                               "stage": g.development_stage.iloc[0], "age": age_years(g.development_stage.iloc[0])},
             "free_annotation")
    if r:
        rows.append(r)
# female calibration per tissue with the male lambda_Y of that tissue
fc = []
for tis, g in female.groupby("tissue", sort=True):
    m = male[male.tissue == tis]
    if len(m) == 0:
        continue
    lam = m.y.sum() / m.N.sum()
    t = zero_table(g, ["donor_id"], lam_y=lambda k, lam=lam: lam)
    if len(t):
        fc.append(t)
tf = pd.concat(fc)
ef = estimate(tf, seed=7)
num["tabula_female"] = {"n_inf": ef["n_inf"], "f": ef["f"]}
# XIST in Y-silent informative male cells (cell-type-matched strata) against female cells
tx = zero_table(male, ["tissue", "donor_id", "cell_type"], min_cells=100).join(male[["XIST"]])
num["tabula_xist"] = {"male_yzero_n": int(tx.zy.sum()), "male_yzero_xist_pos": int((tx[tx.zy].XIST > 0).sum()),
                      "male_ypos_n": int((~tx.zy).sum()), "male_ypos_xist_pos": int((tx[~tx.zy].XIST > 0).sum()),
                      "female_inf_n": int(len(tf)),
                      "female_inf_xist_pos": int((female.loc[tf.index, "XIST"] > 0).sum())}

# ---------------- colon epithelium dataset (normal donors only)
co = load(C / "cells_colon.tsv.gz")
co = co[co.disease == "normal"]
cm = co[co.sex == "male"]
cf = co[co.sex == "female"]
for d, g in cm.groupby("donor_id", sort=True):
    r = site(g, ["donor_id", "tissue"], {"dataset": "colon epithelium", "tissue": "colon epithelium", "donor": str(d),
                                         "stage": g.development_stage.iloc[0],
                                         "age": age_years(g.development_stage.iloc[0])}, "Celltype")
    if r:
        rows.append(r)
lam_c = cm.y.sum() / cm.N.sum()
tcf = zero_table(cf, ["donor_id", "tissue"], lam_y=lambda k: lam_c)
num["colon_female_n_inf"] = int(len(tcf))  # no informative female cells from normal donors in this dataset
num["colon_n_male_donors"] = int(cm.donor_id.nunique())

A = pd.DataFrame(rows)
A["deep_zY"] = A.n_deep_zero / A.n_deep.where(A.n_deep > 0)
A = A.sort_values(["dataset", "tissue", "donor"]).reset_index(drop=True)
A.to_csv(R / "tissues_all.tsv", sep="\t", index=False, float_format="%.6g")
T = A[A.n_inf >= MIN_INF].reset_index(drop=True)
T.to_csv(R / "tissues.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(A[["dataset", "tissue", "donor", "age", "n_inf", "zY", "z_null", "f", "lo", "hi", "f_thinned", "n_inf_ct",
         "f_ct", "lo_ct", "hi_ct", "n_deep", "n_deep_zero", "deep_expected_zero"]].round(4).to_string(), flush=True)
num["min_inf"] = MIN_INF
TS_ = T[T.dataset == "Tabula Sapiens"]
num["tabula_n_male_epi_cells"] = int(len(male))
num["tabula_rows_shown"] = int(len(TS_))
num["tabula_donors_shown"] = sorted(TS_.donor.unique().tolist())
num["tabula_n_donors_shown"] = int(TS_.donor.nunique())
num["tabula_age_range_shown"] = [float(TS_.age.min()), float(TS_.age.max())]
num["colon_n_male_cells_normal"] = int(len(cm))
num["n_rows"] = int(len(T))
KEEP = ["n_inf", "f", "lo", "hi", "n_inf_ct", "f_ct", "lo_ct", "hi_ct", "f_ct_indep", "lo_ct_indep", "hi_ct_indep",
        "age", "n_deep", "n_deep_zero", "deep_expected_zero", "deep_expected_zero_indep"]
num["rows"] = {f"{r['dataset']}|{r['tissue']}|{r['donor']}": {k: float(r[k]) for k in KEEP}
               for r in T.to_dict("records")}
# matching on the authors' finer annotations in place of the CELLxGENE cell type
num["fine_max_abs_diff_pp"] = float(100 * (T.f_fine - T.f_ct).abs().max())
num["fine_single_label_rows"] = sorted(f"{r['tissue']}|{r['donor']}" for r in T.to_dict("records")
                                       if r["n_fine_labels"] == 1)
num["n_rows_f_ct_above_1pct"] = int((T.f_ct > 0.01).sum())
num["n_rows_lo_ct_above_0"] = int((T.lo_ct > 0).sum())
num["n_rows_hi_ct_below_1pct"] = int((T.hi_ct < 0.01).sum())
num["n_deep_cells"] = int(T.n_deep.sum())
num["n_deep_zero"] = int(T.n_deep_zero.sum())
num["deep_expected_zero"] = float(T.deep_expected_zero.sum())
num["deep_expected_zero_indep"] = float(T.deep_expected_zero_indep.sum())
cdon = T[T.dataset == "colon epithelium"]
if len(cdon) >= 3:
    from scipy.stats import spearmanr
    rho, p = spearmanr(cdon.age, cdon.f_ct)
    num["colon_age_spearman"] = {"n": int(len(cdon)), "rho": float(rho), "p": float(p)}
json.dump(num, open(R / "numbers_tissues.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: v for k, v in num.items() if k != "rows"}, indent=1))
