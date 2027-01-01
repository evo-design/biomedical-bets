"""Mouse liver methylation clocks trained on GSE223748 (Mammalian Methylation Consortium; arrays shared with GSE224361
removed), applied to the 59 GSE224361 liver arrays; group contrasts within chips, across chips, and chip-adjusted.

Clocks: ridge regression on standardized beta values of the 2,500 CpGs most positively ("hyper") or most negatively
("hypo") correlated with age in the training livers, and on all CpGs ("all"); age in months; five-fold CV."""
import json

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold

from common import LONG, M_BETA, M_SM, P_BETA, RES, SHORT, chars, read_sm

liver = pd.read_csv(RES / "liver_arrays.tsv", sep="\t", dtype={"chip": str})
beta = pd.read_csv(P_BETA, index_col=0).set_index("CGid")
beta.columns = [c[1:] if c.startswith("X") else c for c in beta.columns]

mm, _ = read_sm(M_SM)
mc = chars(mm)
mmeta = pd.concat([pd.DataFrame({"title": mm["!Sample_title"], "source": mm["!Sample_source_name_ch1"]}), mc], axis=1)
mmeta["sentrix"] = mmeta.title.str.extract(r"(\d{10,12}_R\d{2}C\d{2})")[0]
ml = mmeta[(mmeta.speciescommonname == "Mouse") & (mmeta.source.str.lower() == "liver")].copy()
ml["age"] = pd.to_numeric(ml["age"], errors="coerce")
ml = ml[ml.age.notna()]
all_p = set(pd.read_csv(RES / "liver_arrays.tsv", sep="\t").sentrix)
overlap = set(ml.sentrix) & all_p
ov_groups = liver[liver.sentrix.isin(overlap)].group.value_counts().to_dict()
ml = ml[~ml.sentrix.isin(overlap)]
hdr = pd.read_csv(M_BETA, nrows=0).columns.tolist()
keep = [c for c in hdr[1:] if c in set(ml.sentrix)]
mb = pd.read_csv(M_BETA, usecols=[hdr[0]] + keep, index_col=0, dtype={c: np.float32 for c in keep})
ml = ml.set_index("sentrix").loc[keep]
age = ml.age.values * 12.0
print("training livers", len(age), "overlap removed", len(overlap), ov_groups, flush=True)

cpg = mb.index.intersection(beta.index)
mbx = mb.loc[cpg]
lb = beta.loc[cpg, liver.sentrix.values]
okr = (mbx.notna().mean(axis=1) > 0.95) & lb.notna().all(axis=1)
Xtr = mbx[okr].values.astype(np.float64)
nan = np.isnan(Xtr)
if nan.any():
    Xtr[nan] = np.take(np.nanmean(Xtr, axis=1), np.where(nan)[0])
Xte = lb[okr].values.astype(np.float64)


def age_t(Y, a):
    X = np.column_stack([np.ones_like(a), a])
    xi = np.linalg.inv(X.T @ X)
    B = Y @ X @ xi
    r = Y - B @ X.T
    s2 = (r ** 2).sum(axis=1) / (X.shape[0] - 2)
    return B[:, 1] / np.sqrt(s2 * xi[1, 1])


ALPHAS = np.logspace(-2, 5, 29)


def fit(Y, a, pol, ntop=2500):
    if pol == "all":
        sel = np.arange(Y.shape[0])
    else:
        o = np.argsort(age_t(Y, a), kind="mergesort")
        sel = o[:ntop] if pol == "hypo" else o[::-1][:ntop]
    X = Y[sel].T
    mu, sd = X.mean(0), X.std(0) + 1e-6
    return sel, mu, sd, RidgeCV(alphas=ALPHAS).fit((X - mu) / sd, a)


POLS = ["hyper", "hypo", "all"]
cv = {}
for pol in POLS:
    pred = np.zeros_like(age)
    for tr, te in KFold(5, shuffle=True, random_state=172).split(age):
        sel, mu, sd, m = fit(Xtr[:, tr], age[tr], pol)
        pred[te] = m.predict((Xtr[np.ix_(sel, te)].T - mu) / sd)
    cv[pol] = {"r": float(np.corrcoef(pred, age)[0, 1]), "mae_months": float(np.mean(np.abs(pred - age)))}
print("CV", cv, flush=True)
for pol in POLS:
    sel, mu, sd, m = fit(Xtr, age, pol)
    liver[f"pred_{pol}"] = m.predict((Xte[sel].T - mu) / sd)
liver["chron_months"] = liver.chron_years * 12
for pol in POLS:
    liver[f"acc_{pol}"] = liver[f"pred_{pol}"] - liver.chron_months
liver[["gsm", "mouse", "group", "chip_label", "chron_months"] + [f"pred_{p}" for p in POLS]].to_csv(
    RES / "array_predictions.tsv", sep="\t", index=False, float_format="%.6g")


def contrast(g1, g0, chip=None, var="pred"):
    a, b = liver[liver.group == g1], liver[liver.group == g0]
    if chip:
        a, b = a[a.chip_label == chip], b[b.chip_label == chip]
    out = {"n1": int(len(a)), "n0": int(len(b))}
    for pol in POLS:
        x, y = a[f"{var}_{pol}"].values, b[f"{var}_{pol}"].values
        out[pol] = float(x.mean() - y.mean())
        out[f"p_{pol}"] = float(stats.ttest_ind(x, y, equal_var=False).pvalue) if min(len(x), len(y)) > 1 else None
    return out


CON = {"OldHet-OldIso (separate chips)": contrast("OldHet", "OldIso"),
     "OldHetRec-OldIsoRec (chip A)": contrast("OldHetRec", "OldIsoRec", "A"),
     "OldHetRec-OldIsoRec (all)": contrast("OldHetRec", "OldIsoRec"),
     "YoungHet-YoungIso (separate chips)": contrast("YoungHet", "YoungIso", var="acc"),
     "YoungHet-YoungHetRec acc (chip C)": contrast("YoungHet", "YoungHetRec", "C", var="acc"),
     "ST_OldHet-ST_OldIso (balanced)": contrast("ST_OldHet", "ST_OldIso"),
     "ST_OldIso-ST_YoungIso (control)": contrast("ST_OldIso", "ST_YoungIso"),
     "OldIso-YoungIso": contrast("OldIso", "YoungIso")}
lt = liver[liver.group.isin(LONG)].copy()
adj = {}
for pol in POLS:
    f = smf.ols(f"acc_{pol} ~ C(group, Treatment('OldIso')) + C(chip_label)", data=lt.reset_index(drop=True)).fit()
    for g1, g0 in [("OldHet", "OldIso"), ("YoungHet", "YoungIso"), ("OldHetRec", "OldIsoRec"), ("YoungIsoRec", "YoungIso")]:
        L = np.zeros(len(f.params))
        for g, s in ((g1, 1), (g0, -1)):
            k = f"C(group, Treatment('OldIso'))[T.{g}]"
            if k in f.params.index:
                L[list(f.params.index).index(k)] += s
        t = f.t_test(L)
        ci = t.conf_int()[0]
        adj.setdefault(f"{g1}-{g0}", {})[pol] = {"est": float(t.effect[0]), "lo": float(ci[0]), "hi": float(ci[1]),
                                                 "p": float(t.pvalue)}
    adj.setdefault("chip_coefs", {})[pol] = {k: float(v) for k, v in f.params.items() if "chip" in k}
st = liver[liver.group.isin(SHORT)].reset_index(drop=True)
chipfx = {}
for pol in POLS:
    f1 = smf.ols(f"pred_{pol} ~ C(group) + C(chip_label)", data=st).fit()
    f0 = smf.ols(f"pred_{pol} ~ C(group)", data=st).fit()
    F, p, _ = f1.compare_f_test(f0)
    chipfx[pol] = {"F": float(F), "p": float(p)}
out = {"train_n": int(len(age)), "train_age_months": [float(age.min()), float(age.max())], "overlap_removed": len(overlap),
       "overlap_groups": ov_groups, "train_cpgs": int(okr.sum()), "cv": cv, "contrasts": CON, "chip_adjusted": adj,
       "short_term_chip_F": chipfx, "group_means": liver.groupby("group")[[f"pred_{p}" for p in POLS]].mean().to_dict()}
json.dump(out, open(RES / "array_clock.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: out[k] for k in ("contrasts", "chip_adjusted", "short_term_chip_F")}, indent=1))
