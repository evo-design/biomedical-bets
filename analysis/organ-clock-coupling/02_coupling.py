"""Within-donor coupling of tissue-specific transcriptomic age estimates across organs in GTEx v8.

Tissues: GTEx tissue types (SMTSD) with at least 150 donors, cultured cells excluded; one sample per donor and tissue
(highest RIN). For each tissue and model, a ridge-regression clock is fitted by 5-fold cross-validation on log2(TPM+1)
of expressed genes (mean >= 1), with covariates regressed out of the genes inside each fold (fitted on the training
part) and the 5,000 most variable training genes standardized; the target is the midpoint of the donor's 10-year age
bracket. Age acceleration = out-of-fold prediction residualized on age-bracket indicators and the model's covariates.

Models
  T        technical covariates: sex, Hardy scale, ischemic time (+ square), RIN (+ square), PAXgene fixative time
           (+ square), exonic, intronic and rRNA rates, autolysis score, collection center, expression batch
  TC       T plus seven compartment marker scores (myeloid, T/NK, B/plasma, neutrophil, endothelial, smooth muscle and
           pericyte, fibroblast)
  Rand250  T covariates, 250 randomly chosen expressed genes
  Par250   T covariates, the 250 genes most enriched in the tissue's organ (against the median of other organs) that are
           not markers and correlate below |0.3| with every compartment score in that tissue

Coupling of a tissue pair from different organs (SMTS) with at least 80 shared donors = Pearson r of the two age
accelerations over shared donors. Decade-binning floor of a pair = slope_i * slope_j * (100 / 12) / (sd_i * sd_j), the
correlation that 10-year age brackets alone would induce (slope = regression of prediction on bracket midpoint).
Subsets (same age accelerations, at least 40 shared donors): fast deaths (Hardy 1-2), slow deaths (Hardy 3-4), ventilator
cases (Hardy 0), and
donors whose two samples differ in both expression batch and nucleic-acid isolation batch.

Writes results/pairs.tsv, results/tissues.tsv, results/summary.json and results/aa_T.tsv.gz.
"""
import json
import time

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold

from common import COMP, RES, SATTR, SPHEN, WORK, need

t0 = time.time()
RES.mkdir(exist_ok=True)
E = np.load(need(WORK / "gtex_log2tpm1.npy"), mmap_mode="r")
genes = pd.read_csv(WORK / "gtex_genes.tsv", sep="\t")["symbol"].values
samples = pd.read_csv(WORK / "gtex_samples.tsv", sep="\t")["SAMPID"].values
sa = pd.read_csv(need(SATTR), sep="\t", low_memory=False).set_index("SAMPID")
sp = pd.read_csv(need(SPHEN), sep="\t").set_index("SUBJID")
meta = sa.loc[samples].copy()
meta["col"] = np.arange(len(samples))
meta["SUBJID"] = [s.split("-")[0] + "-" + s.split("-")[1] for s in samples]
meta = meta.join(sp, on="SUBJID")
amap = {"20-29": 25, "30-39": 35, "40-49": 45, "50-59": 55, "60-69": 65, "70-79": 75}
meta["age"] = meta["AGE"].map(amap).astype(float)
meta = meta[~meta["SMTSD"].astype(str).str.startswith("Cells -")]
meta = meta.sort_values("SMRIN", ascending=False).drop_duplicates(["SMTSD", "SUBJID"])
cnt = meta.groupby("SMTSD")["SUBJID"].nunique()
tissues = sorted(cnt[cnt >= 150].index)
donors = sorted(meta[meta.SMTSD.isin(tissues)].SUBJID.unique())
print(f"{len(tissues)} tissues with >=150 donors; {len(donors)} donors", flush=True)

g2i = {}
for i, g in enumerate(genes):
    g2i.setdefault(g, i)
marker_set = {g for v in COMP.values() for g in v}


def zcol(v):
    v = pd.to_numeric(pd.Series(v), errors="coerce").values.astype(float)
    if not np.isfinite(v).any():
        return None
    v = np.where(np.isfinite(v), v, np.nanmedian(v))
    s = v.std()
    return (v - v.mean()) / s if s > 1e-8 else None


def dummies(series, min_n=15):
    s = pd.Series(series).fillna("NA").astype(str)
    vc = s.value_counts()
    s = s.where(s.isin(set(vc[vc >= min_n].index)), "OTHER")
    d = pd.get_dummies(s, drop_first=True, dtype=float)
    return d.values if d.shape[1] else None


def tech_cov(m):
    cols = [np.ones((len(m), 1))]
    if m["SEX"].nunique() > 1:
        cols.append((m["SEX"].values == 2).astype(float)[:, None])
    d = dummies(m["DTHHRDY"].fillna(-1).astype(int), 5)
    if d is not None:
        cols.append(d)
    for c, sq in [("SMTSISCH", True), ("SMRIN", True), ("SMTSPAX", True), ("SMEXNCRT", False), ("SMNTRNRT", False),
                  ("SMRRNART", False), ("SMATSSCR", False)]:
        zz = zcol(m[c].values)
        if zz is not None:
            cols.append(zz[:, None])
            if sq:
                cols.append((zz ** 2)[:, None])
    for c in ["SMCENTER", "SMGEBTCH"]:
        d = dummies(m[c], 15)
        if d is not None:
            cols.append(d)
    return np.hstack(cols)


def resid(Xtr, Ctr, Xte, Cte):
    B = np.linalg.solve(Ctr.T @ Ctr + 1e-6 * np.eye(Ctr.shape[1]), Ctr.T @ Xtr)
    return Xtr - Ctr @ B, Xte - Cte @ B


def fit_clock(X, y, C, seed=0, n_top=5000):
    oof = np.full(len(y), np.nan)
    for tr, te in KFold(5, shuffle=True, random_state=seed).split(X):
        Xtr, Xte = resid(X[tr], C[tr], X[te], C[te])
        if Xtr.shape[1] > n_top:
            top = np.argpartition(Xtr.var(0), -n_top)[-n_top:]
            Xtr, Xte = Xtr[:, top], Xte[:, top]
        mu, sd = Xtr.mean(0), Xtr.std(0)
        sd[sd < 1e-8] = 1
        m = RidgeCV(alphas=np.logspace(0, 5, 11)).fit((Xtr - mu) / sd, y[tr])
        oof[te] = m.predict((Xte - mu) / sd)
    return oof, stats.pearsonr(oof, y)[0], np.cov(oof, y)[0, 1] / np.var(y, ddof=1)


def age_accel(pred, m, C):
    Z = np.hstack([C, pd.get_dummies(m["AGE"].astype(str), drop_first=True, dtype=float).values])
    return pred - Z @ np.linalg.lstsq(Z, pred, rcond=None)[0]


d2r = {d: i for i, d in enumerate(donors)}
models = ["T", "TC", "Rand250", "Par250"]
AA = {k: np.full((len(donors), len(tissues)), np.nan) for k in models}
SL = {k: np.full(len(tissues), np.nan) for k in models}
CR = {k: np.full(len(tissues), np.nan) for k in models}
GEB = np.full((len(donors), len(tissues)), "", dtype=object)
NAB = np.full((len(donors), len(tissues)), "", dtype=object)
rng = np.random.default_rng(1)
MED = np.column_stack([np.median(np.asarray(E[:, meta.loc[meta.SMTSD == t, "col"].values], dtype=np.float32), axis=1)
                       for t in tissues])
organ_of = meta.drop_duplicates("SMTSD").set_index("SMTSD")["SMTS"].to_dict()
trows = []
for ti, t in enumerate(tissues):
    m = meta[meta.SMTSD == t]
    Xall = np.asarray(E[:, m["col"].values], dtype=np.float64).T
    expr = Xall.mean(0) >= 1.0
    y = m["age"].values
    C = tech_cov(m)
    cs = []
    for gl in COMP.values():
        sub = Xall[:, [g2i[g] for g in gl if g in g2i]]
        cs.append(((sub - sub.mean(0)) / np.where(sub.std(0) > 1e-8, sub.std(0), 1)).mean(1))
    CS = np.column_stack(cs)
    CS = (CS - CS.mean(0)) / np.where(CS.std(0) > 1e-8, CS.std(0), 1)
    Xe = Xall[:, expr]
    gi_expr = np.where(expr)[0]
    oth = [j for j, u in enumerate(tissues) if organ_of[u] != organ_of[t]]
    enr = MED[gi_expr, ti] - np.median(MED[gi_expr][:, oth], axis=1)
    Xz = (Xe - Xe.mean(0)) / np.where(Xe.std(0) > 1e-8, Xe.std(0), 1)
    rmax = np.max(np.abs(Xz.T @ CS / len(Xe)), axis=1)
    ok = (rmax < 0.3) & np.array([genes[g] not in marker_set for g in gi_expr])
    par_idx = np.where(ok)[0][np.argsort(-enr[ok])][:250]
    rand_idx = rng.choice(Xe.shape[1], 250, replace=False)
    rows = [d2r[s] for s in m["SUBJID"].values]
    GEB[rows, ti] = m["SMGEBTCH"].astype(str).values
    NAB[rows, ti] = m["SMNABTCH"].astype(str).values
    for name, Xin, Cin in [("T", Xe, C), ("TC", Xe, np.hstack([C, CS])), ("Rand250", Xe[:, rand_idx], C),
                           ("Par250", Xe[:, par_idx], C)]:
        oof, r, sl = fit_clock(Xin, y, Cin)
        AA[name][rows, ti] = age_accel(oof, m, Cin)
        SL[name][ti], CR[name][ti] = sl, r
    trows.append(dict(tissue=t, organ=organ_of[t], n_donors=len(m), n_genes=int(Xe.shape[1]),
                      **{f"clock_r_{k}": CR[k][ti] for k in models}, **{f"slope_{k}": SL[k][ti] for k in models}))
    print(f"{ti + 1}/{len(tissues)} {t[:28]:28s} n={len(m)} r_T={CR['T'][ti]:.3f} r_TC={CR['TC'][ti]:.3f} "
          f"r_Par={CR['Par250'][ti]:.3f} r_Rand={CR['Rand250'][ti]:.3f} [{time.time() - t0:.0f}s]", flush=True)

hardy = meta.drop_duplicates("SUBJID").set_index("SUBJID").loc[donors, "DTHHRDY"].values
VAR_U = 100 / 12
prow = []
for i in range(len(tissues)):
    for j in range(i + 1, len(tissues)):
        if organ_of[tissues[i]] == organ_of[tissues[j]]:
            continue
        v = np.isfinite(AA["T"][:, i]) & np.isfinite(AA["T"][:, j])
        if v.sum() < 80:
            continue
        row = dict(tissue1=tissues[i], tissue2=tissues[j], n=int(v.sum()))
        for k in models:
            xi, xj = AA[k][v, i], AA[k][v, j]
            row[f"r_{k}"] = stats.pearsonr(xi, xj)[0]
            row[f"floor_{k}"] = SL[k][i] * SL[k][j] * VAR_U / (xi.std() * xj.std())
        diffb = v & (GEB[:, i] != GEB[:, j]) & (NAB[:, i] != NAB[:, j])
        for lab, msk in [("fast", v & np.isin(hardy, [1, 2])), ("slow", v & np.isin(hardy, [3, 4])), ("vent", v & (hardy == 0)),
                         ("diffbatch", diffb)]:
            row[f"n_{lab}"] = int(msk.sum())
            for k in ["T", "TC"]:
                row[f"r_{k}_{lab}"] = stats.pearsonr(AA[k][msk, i], AA[k][msk, j])[0] if msk.sum() >= 40 else np.nan
        prow.append(row)
P = pd.DataFrame(prow).sort_values(["tissue1", "tissue2"]).reset_index(drop=True)
P.to_csv(RES / "pairs.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(trows).to_csv(RES / "tissues.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(AA["T"], index=donors, columns=tissues).rename_axis("SUBJID").to_csv(
    RES / "aa_T.tsv.gz", sep="\t", float_format="%.5f", compression={"method": "gzip", "mtime": 0})

S = dict(n_samples_freeze=len(samples), n_tissues=len(tissues), n_donors=len(donors), n_organs=len(set(organ_of[t] for t in tissues)), n_pairs=len(P))
for k in models:
    S[k] = dict(mean_r=P[f"r_{k}"].mean(), median_r=P[f"r_{k}"].median(), frac_pos=(P[f"r_{k}"] > 0).mean(),
                mean_floor=P[f"floor_{k}"].mean(), mean_excess=(P[f"r_{k}"] - P[f"floor_{k}"]).mean(),
                median_clock_r=float(np.nanmedian(CR[k])))
for lab in ["fast", "slow", "vent", "diffbatch"]:
    for k in ["T", "TC"]:
        x = P[f"r_{k}_{lab}"].dropna()
        S[f"{k}_{lab}"] = dict(n_pairs=len(x), mean_r=x.mean())
    sub = P[P[f"r_T_{lab}"].notna()]
    S[f"T_all_same_pairs_as_{lab}"] = sub["r_T"].mean()
S["TC_retained_fraction_of_T"] = S["TC"]["mean_r"] / S["T"]["mean_r"]
S["T_over_floor"] = S["T"]["mean_r"] / S["T"]["mean_floor"]
S["Par250_vs_Rand250"] = dict(paired_t_p=float(stats.ttest_rel(P.r_Par250, P.r_Rand250).pvalue),
                              wilcoxon_p=float(stats.wilcoxon(P.r_Par250, P.r_Rand250).pvalue))
S["T_one_sample_wilcoxon_p"] = float(stats.wilcoxon(P.r_T - P.floor_T).pvalue)
S["n_pairs_T_gt_TC"] = int((P.r_T > P.r_TC).sum())
S["corr_T_TC_pairs"] = float(stats.pearsonr(P.r_T, P.r_TC)[0])
json.dump(S, open(RES / "summary.json", "w"), indent=1, default=float)
print(json.dumps(S, indent=1, default=float), flush=True)
print(f"done {time.time() - t0:.0f}s", flush=True)
