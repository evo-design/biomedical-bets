"""Background-corrected methylation change at age CpGs after transient reprogramming (GSE165179).

Each transiently reprogrammed (or failed) fibroblast array is paired with the negative control of the same donor, day,
and experiment. Per pair, delta = sample beta minus control beta at every CpG measured in GSE165179 (cg probes, no
missing values), the Hannum blood arrays, and the dermis arrays. Background CpGs are those unrelated to age in both
references (|age t| < 1 in each). The background change is averaged within 50 bins of the control's beta (width
0.02), and each CpG's delta minus its bin's background mean is its corrected change.

Age references: Hannum blood (GSE40279; age-hyper t >= 10, age-hypo t <= -10) and dermis (GSE51954; the 2,000 CpGs
with the largest |age t|, split by sign; beta ~ age + sex on donor means). Scores are signed so that a positive value
means a change toward a younger state (age-hyper: -delta; age-hypo: +delta). Group means are tested with exact
sign-flip tests over pairs. Writes results/ tables.
"""
import itertools
import time

import numpy as np
import pandas as pd

from common import RES, T_CUT, age_t, hannum_meta, pair_list, read_dermis, read_gill, read_hannum

t0 = time.time()


def log(*a):
    print(f"[{time.time() - t0:7.1f}s]", *a, flush=True)


RES.mkdir(parents=True, exist_ok=True)
hmeta = hannum_meta()
hb = read_hannum(hmeta)
HV = hb.values
nanmask = np.isnan(HV)
if nanmask.any():
    HV = np.where(nanmask, np.nanmean(HV, axis=1)[:, None], HV)
_, ht = age_t(HV.astype(np.float64), hmeta.age.values.astype(float), hmeta.male.values.astype(float))
han = pd.Series(ht, index=hb.index)
del hb, HV
log("Hannum t done")

dd, dmean = read_dermis()
_, dt = age_t(dmean.values.T.astype(np.float64), dd.age.values, (dd.gender == "male").astype(float).values)
derm_t = pd.Series(dt, index=dmean.columns)
derm_slope_sign = pd.Series(np.sign(dt), index=dmean.columns)
log("dermis donors", len(dd), "ages", int(dd.age.min()), "to", int(dd.age.max()), "CpGs", dmean.shape[1])
dref = {"n_dermis_donors": int(len(dd)), "dermis_age_min": float(dd.age.min()), "dermis_age_max": float(dd.age.max())}
del dmean

M = read_gill(cg_only=True)
cols = M.columns.tolist()
PT, PF = pair_list(cols, "transiently_reprogrammed"), pair_list(cols, "failed_to_transiently_reprogram")
common = M.index.intersection(han.index).intersection(derm_t.index)
M, han, derm_t = M.loc[common], han.loc[common], derm_t.loc[common]
dtop = derm_t.abs().sort_values(ascending=False).index[:2000]
sets = {"hannum_hyper": common[(han >= T_CUT).values], "hannum_hypo": common[(han <= -T_CUT).values],
        "dermis_hyper": dtop[(derm_t[dtop] > 0).values], "dermis_hypo": dtop[(derm_t[dtop] < 0).values]}
bg = common[((han.abs() < 1) & (derm_t.abs() < 1)).values]
sizes = {"n_cpgs_common": int(len(common)), "n_background": int(len(bg)),
         "dermis_top2000_min_abs_t": float(derm_t.abs()[dtop].min()), **{f"n_{k}": int(len(v)) for k, v in sets.items()},
         "n_pairs_transient": len(PT), "n_pairs_failed": len(PF), **dref}
log(sizes)
pd.DataFrame([sizes]).to_csv(RES / "background_sets.tsv", sep="\t", index=False, float_format="%.6g")

isbg = M.index.isin(bg)
idx = {k: M.index.isin(v) for k, v in sets.items()}
rows = []
for grp, P in (("transient", PT), ("failed", PF)):
    for a, n, day, donor in P:
        d = (M[a] - M[n]).values.astype(np.float64)
        base = M[n].values
        bins = np.clip((base / 0.02).astype(int), 0, 49)
        bmean = pd.Series(d[isbg]).groupby(bins[isbg]).mean()
        r = d - bmean.reindex(range(50)).fillna(0.0).values[bins]
        row = {"group": grp, "array": a, "control": n, "day": day, "donor": donor,
               "background_mean_change": float(d[isbg].mean()), "genome_mean_change": float(d.mean())}
        for k in sets:
            s = -1.0 if k.endswith("hyper") else 1.0
            row[f"{k}_raw"] = float(s * d[idx[k]].mean())
            row[f"{k}_corrected"] = float(s * r[idx[k]].mean())
        rows.append(row)
df = pd.DataFrame(rows)
df.to_csv(RES / "background_per_pair.tsv", sep="\t", index=False, float_format="%.6g")


def signflip(x):
    x = np.asarray(x, float)
    fl = np.array(list(itertools.product([1, -1], repeat=len(x))))
    return float(np.mean(np.abs((fl * x).mean(1)) >= abs(x.mean()) - 1e-12))


summ = []
for grp in ("transient", "failed"):
    for lab, sel in (("day17", lambda d: d == 17), ("days10_15", lambda d: d < 17), ("all", lambda d: d > 0)):
        sub = df[(df.group == grp) & sel(df.day)]
        out = {"group": grp, "subset": lab, "n": len(sub), "background_mean_change": sub.background_mean_change.mean(),
               "background_npos": int((sub.background_mean_change > 0).sum())}
        for k in sets:
            for kind in ("raw", "corrected"):
                v = sub[f"{k}_{kind}"]
                out[f"{k}_{kind}_mean"] = v.mean()
                out[f"{k}_{kind}_npos"] = int((v > 0).sum())
                out[f"{k}_{kind}_p"] = signflip(v)
        summ.append(out)
S = pd.DataFrame(summ)
S.to_csv(RES / "background_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(S.T.to_string())
log("done")
