"""Polarity-specific blood clocks applied to transiently reprogrammed fibroblasts (GSE40279 -> GSE165179).

1. Age t of every CpG shared by the Hannum blood arrays and the GSE165179 matrix (OLS, beta ~ age + sex, 656 people).
   Age-hyper CpGs: t >= 10; age-hypo CpGs: t <= -10.
2. Two ridge clocks trained on Hannum: one on the 2,500 CpGs with the most positive age t (hyper-only), one on the
   2,500 most negative (hypo-only). Nested 5-fold cross-validation chooses the CpGs inside each training fold; the
   final clocks are refit on all 656 people.
3. Each clock is applied to all 96 GSE165179 arrays. Delta = sample prediction minus the mean prediction of its
   controls: all negative-control fibroblasts of the same donor ("donor"), or the negative control of the same donor,
   day, and experiment ("sameday"). Intermediates (factor on) are compared with negative-control intermediates.
4. Per sample, the median methylation change at the age-hyper and age-hypo CpGs, and the genome-wide mean change.
Writes results/ tables.
"""
import json
import time

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold

from common import ALPHAS, N_CLOCK, RES, T_CUT, age_t, gill_meta, hannum_meta, read_gill, read_hannum

t0 = time.time()


def log(*a):
    print(f"[{time.time() - t0:7.1f}s]", *a, flush=True)


RES.mkdir(parents=True, exist_ok=True)
hmeta = hannum_meta()
hb = read_hannum(hmeta)
gb = read_gill(cg_only=False)
gm = gill_meta()
gm.to_csv(RES / "gill_samples.tsv", sep="\t")   # the GSE165179 sample table, so 03_numbers.py reads results/ only
meta = gm.loc[gb.columns]
log("Hannum", hb.shape, "GSE165179", gb.shape)
shared = hb.index.intersection(gb.index)
hb, gb = hb.loc[shared], gb.loc[shared]
nan_h = hb.isna().sum(axis=1)
keep = (nan_h < 0.1 * hb.shape[1]).values
hb, gb = hb[keep], gb[keep]
H = hb.values.astype(np.float64)
if np.isnan(H).any():   # row-mean imputation of the few missing Hannum values (counted below)
    rm = np.nanmean(H, axis=1, keepdims=True)
    H = np.where(np.isnan(H), rm, H)
G = gb.values.astype(np.float64)
agev, malev = hmeta.age.values.astype(float), hmeta.male.values.astype(float)
slope, t_all = age_t(H, agev, malev)
hyper, hypo = t_all >= T_CUT, t_all <= -T_CUT
summary = {"n_hannum": int(len(agev)), "hannum_age_min": float(agev.min()), "hannum_age_max": float(agev.max()),
           "n_shared_cpgs": int(len(shared)), "n_cpgs_kept": int(keep.sum()), "n_hannum_missing_imputed_rows":
           int((nan_h[keep] > 0).sum()), "n_age_hyper": int(hyper.sum()), "n_age_hypo": int(hypo.sum())}
log(summary)
pd.DataFrame({"cpg": gb.index, "slope": slope, "t": t_all})[hyper | hypo].to_csv(
    RES / "hannum_age_cpgs.tsv", sep="\t", index=False, float_format="%.6g")


def fit_clock(Xtr, ytr, mtr, polarity):
    _, tt = age_t(Xtr, ytr, mtr)
    idx = np.argsort(-tt)[:N_CLOCK] if polarity == "hyper" else np.argsort(tt)[:N_CLOCK]
    return idx, RidgeCV(alphas=ALPHAS).fit(Xtr[idx].T, ytr)


kf = KFold(5, shuffle=True, random_state=0)
cv = []
for pol in ("hyper", "hypo"):
    pred = np.zeros_like(agev)
    for tr, te in kf.split(agev):
        idx, m = fit_clock(H[:, tr], agev[tr], malev[tr], pol)
        pred[te] = m.predict(H[idx][:, te].T)
    idx, m = fit_clock(H, agev, malev, pol)
    cv.append({"clock": pol, "cv_r": float(np.corrcoef(pred, agev)[0, 1]),
               "cv_mae": float(np.mean(np.abs(pred - agev))), "alpha": float(m.alpha_), "n_cpgs": int(len(idx)),
               "min_abs_t": float(np.min(np.abs(t_all[idx])))})
    meta[f"clock_{pol}"] = m.predict(G[idx].T)
    log("clock", cv[-1])
pd.DataFrame(cv).to_csv(RES / "clock_cv.tsv", sep="\t", index=False, float_format="%.6g")
meta[["gsm", "grp", "day", "donor", "exp", "donor_age", "clock_hyper", "clock_hypo"]].to_csv(
    RES / "clock_predictions.tsv", sep="\t", float_format="%.6f")

col = {c: i for i, c in enumerate(gb.columns)}


def controls(s, scheme):
    m = meta.loc[s]
    neg = "NEG_INT" if m.grp in ("ON", "FAILING_INT") else "NEG"
    if scheme == "donor":
        sel = meta[(meta.grp == neg) & (meta.donor == m.donor)]
    else:
        sel = meta[(meta.grp == neg) & (meta.donor == m.donor) & (meta.day == m.day) & (meta.exp == m.exp)]
    return list(sel.index)


rows, shift = [], []
for s in meta.index:
    if meta.at[s, "grp"] not in ("OFF", "FAILED", "ON"):
        continue
    for scheme in ("donor", "sameday"):
        cc = controls(s, scheme)
        if not cc:
            raise ValueError(f"no {scheme} controls for {s}")
        rows.append({"sample": s, "grp": meta.at[s, "grp"], "donor": meta.at[s, "donor"], "day": int(meta.at[s, "day"]),
                     "exp": meta.at[s, "exp"], "scheme": scheme, "n_ctrl": len(cc),
                     "d_hyper": float(meta.at[s, "clock_hyper"] - meta.loc[cc, "clock_hyper"].mean()),
                     "d_hypo": float(meta.at[s, "clock_hypo"] - meta.loc[cc, "clock_hypo"].mean())})
        d = G[:, col[s]] - G[:, [col[c] for c in cc]].mean(axis=1)
        shift.append({"sample": s, "grp": meta.at[s, "grp"], "day": int(meta.at[s, "day"]), "scheme": scheme,
                      "median_change_age_hyper": float(np.median(d[hyper])),
                      "median_change_age_hypo": float(np.median(d[hypo])),
                      "mean_change_all": float(d.mean()), "median_change_all": float(np.median(d))})
cd = pd.DataFrame(rows)
cd.to_csv(RES / "clock_deltas.tsv", sep="\t", index=False, float_format="%.6f")
pd.DataFrame(shift).to_csv(RES / "methylation_shift.tsv", sep="\t", index=False, float_format="%.6g")

# group summaries (one-sample t tests of the deltas against zero)
summ = []
for scheme in ("donor", "sameday"):
    for grp in ("OFF", "FAILED", "ON"):
        sub = cd[(cd.scheme == scheme) & (cd.grp == grp)]
        for day in ["all"] + sorted(sub.day.unique()):
            x = sub if day == "all" else sub[sub.day == day]
            r = {"scheme": scheme, "grp": grp, "day": day, "n": len(x)}
            for k in ("hyper", "hypo"):
                v = x[f"d_{k}"]
                r[f"{k}_mean"] = v.mean()
                r[f"{k}_npos"] = int((v > 0).sum())
                r[f"{k}_p"] = stats.ttest_1samp(v, 0).pvalue if len(v) > 1 else np.nan
            summ.append(r)
pd.DataFrame(summ).to_csv(RES / "clock_delta_summary.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(summary, open(RES / "reference_summary.json", "w"), indent=1)
print(pd.DataFrame(summ).round(3).to_string())
log("done")
