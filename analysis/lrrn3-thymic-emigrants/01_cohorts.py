"""LRRN3 and recent thymic emigrant (RTE) markers in naive CD4 T cells of OneK1K (10x 3') and AIDA (10x 5').

Usage: python3 01_cohorts.py <onek1k|aida>      (heavy: one pass over a 4.4 or 10.5 GB h5ad; runs in compute.sbatch)

One chunked pass over the raw count matrix gives, for every cell, the total count, the LRRN3 count, and the summed
count of five RTE markers (SOX4, TOX, PECAM1, CR2, PTK7); the naive CD4 rows are kept whole. Then:

  age      donor pseudobulk log2(CPM + 1) of LRRN3 in naive CD4 cells ~ age + sex + log10(cells) + mean count + batch
           (OneK1K pool, AIDA donor-ID prefix: country, or LONZA for commercial donors); donors with >= 10 naive CD4 cells. Repeated in
           RTE-marker-negative naive CD4 cells only.
  codet    Mantel-Haenszel log odds ratio of LRRN3 detection (>= 1 count) in RTE-marker-positive (any of the five >= 1)
           against RTE-marker-negative naive CD4 cells, strata donor x within-donor count quintile; donors with >= 200
           naive CD4 cells. Donor-level odds ratios, a SOX4-only flag, and the same statistic for every gene detected
           in 0.5 to 2 times as many cells as LRRN3 (detection-matched null; the five markers excluded), plus reference
           genes. A donor odds ratio is defined only when both of its Mantel-Haenszel sums are positive, which with
           sparse counts favors positive values, so the share of defined donors with a positive odds ratio is compared
           with its null distribution: LRRN3-positive cells reassigned at random to marker-positive and -negative
           cells within each stratum (hypergeometric, fixed margins), 1,000 draws with a fixed seed.
  readout  donor models: naive CD4 LRRN3 ~ donor RTE-positive fraction + age + covariates (all naive CD4 cells, and
           RTE-negative cells only); whole-PBMC LRRN3 ~ RTE fraction + naive CD4 and naive CD8 fractions + age + sex
           + batch, also with log10 PBMC number and mean PBMC count per cell added (depth sensitivity); and the share
           of the naive CD4 age slope removed by adding the RTE fraction (same donors).

Writes results/<cohort>_age.tsv, <cohort>_codet.tsv, <cohort>_donor_codet.tsv, <cohort>_reference_genes.tsv,
<cohort>_readout.tsv, <cohort>_donors.tsv, and <cohort>_matched_genes.tsv.gz (for Fig. 1B).
"""
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import read_elem

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "lrrn3-thymic-emigrants"
R = HERE / "results"
W = DATA / SLUG / "work"
R.mkdir(exist_ok=True)
W.mkdir(parents=True, exist_ok=True)
cohort = sys.argv[1]
CFG = {
    "onek1k": dict(f=DATA / SLUG / "dl" / "onek1k" / "a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad", x="X", var="var",
                   lab="predicted.celltype.l2", n4="CD4 Naive", n8="CD8 Naive"),
    "aida": dict(f=DATA / SLUG / "dl" / "aida" / "a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad", x="raw/X", var="raw/var",
                 lab="author_cell_type", n4="CD4+_T_naive", n8="CD8+_T_naive"),
}[cohort]
RTE = ["SOX4", "TOX", "PECAM1", "CR2", "PTK7"]
REF = ["CCR7", "SELL", "LEF1", "TCF7", "SATB1", "CD248", "IKZF2", "CD38", "BACH2", "NELL2"]

t0 = time.time()
h = h5py.File(CFG["f"], "r")
obs = read_elem(h["obs"])
sym = read_elem(h[CFG["var"]])["feature_name"].astype(str).values
G = len(sym)


def col(g):
    w = np.flatnonzero(sym == g)
    assert len(w) == 1, (g, len(w))
    return int(w[0])


iL = col("LRRN3")
irte = np.array([col(g) for g in RTE])
lab = obs[CFG["lab"]].astype(str).values
is4 = lab == CFG["n4"]
assert is4.sum() > 1000 and (lab == CFG["n8"]).sum() > 1000
N = len(obs)
print(cohort, "cells", N, "genes", G, "naive CD4", int(is4.sum()), flush=True)

indptr = h[CFG["x"]]["indptr"][:]
dd, di = h[CFG["x"]]["data"], h[CFG["x"]]["indices"]
tot, lr, rte = np.zeros(N), np.zeros(N), np.zeros(N)
parts = []
for s in range(0, N, 50_000):
    e = min(N, s + 50_000)
    a, b = indptr[s], indptr[e]
    d = dd[a:b]
    ix = di[a:b].astype(np.int32)
    if s == 0:
        assert np.all(np.mod(d[:200_000], 1) == 0), "matrix is not raw integer counts"
    rowid = np.repeat(np.arange(e - s), np.diff(indptr[s:e + 1]))
    tot[s:e] = np.bincount(rowid, weights=d, minlength=e - s)
    m = ix == iL
    lr[s:e] = np.bincount(rowid[m], weights=d[m], minlength=e - s)
    m = np.isin(ix, irte)
    rte[s:e] = np.bincount(rowid[m], weights=d[m], minlength=e - s)
    rows = np.flatnonzero(is4[s:e])
    if len(rows):
        M = sp.csr_matrix((d, ix, indptr[s:e + 1] - a), shape=(e - s, G))
        parts.append(M[rows])
X = sp.vstack(parts).tocsr()
del parts
print("scanned, naive CD4 matrix", X.shape, "sec", round(time.time() - t0), flush=True)

o = pd.DataFrame({"donor": obs["donor_id"].astype(str).values, "lab": lab, "tot": tot, "lr": lr, "rte": rte})
if cohort == "onek1k":
    o["age"] = pd.to_numeric(obs["age"], errors="coerce").values
    o["batch"] = obs["pool_number"].astype(str).values
else:
    o["age"] = obs["development_stage"].astype(str).str.extract(r"^(\d+)-year-old")[0].astype(float).values
    o["batch"] = o.donor.str.extract(r"^([A-Za-z]+)")[0].values
o["male"] = (obs["sex"].astype(str).values == "male").astype(float)
nv = o[is4].reset_index(drop=True)
assert np.allclose(nv.tot.values, np.asarray(X.sum(1)).ravel())


def ols(D, y, cov, fe, targets):
    Xd = [np.ones(len(D))] + [D[c].values.astype(float) for c in cov]
    names = ["const"] + cov
    if fe:
        dm = pd.get_dummies(D[fe].astype(str), drop_first=True).astype(float)
        dm = dm.loc[:, dm.sum(axis=0) > 0]
        Xd += [dm[c].values for c in dm.columns]
        names += list(dm.columns)
    Xd = np.column_stack(Xd)
    yy = D[y].values
    beta, *_ = np.linalg.lstsq(Xd, yy, rcond=None)
    r = yy - Xd @ beta
    df = len(yy) - np.linalg.matrix_rank(Xd)
    cv = (r @ r / df) * np.linalg.pinv(Xd.T @ Xd)
    return {t: (float(beta[names.index(t)]), float(beta[names.index(t)] / np.sqrt(cv[names.index(t), names.index(t)])))
            for t in targets}


# ------------------------------------------------------------------ age: pseudobulk per-cell decline
age_rows = []
for cells, tag in [(nv, "all"), (nv[nv.rte == 0], "rte_negative")]:
    D = cells.groupby("donor").agg(lr=("lr", "sum"), lib=("tot", "sum"), n=("lr", "size"), mean_umi=("tot", "mean"),
                                   age=("age", "first"), male=("male", "first"), batch=("batch", "first"))
    D = D[(D.n >= 10) & D.age.notna()].copy()
    D["y"] = np.log2(D.lr / D.lib * 1e6 + 1)
    D["lncell"] = np.log10(D.n)
    (b, t), = ols(D, "y", ["age", "male", "lncell", "mean_umi"], "batch", ["age"]).values()
    age_rows.append(dict(cells=tag, n_donors=len(D), beta_age=b, t_age=t))
    print(age_rows[-1], flush=True)
pd.DataFrame(age_rows).to_csv(R / f"{cohort}_age.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ codet: Mantel-Haenszel co-detection
cnt = nv.groupby("donor").size()
keep = (nv.donor.map(cnt) >= 200).values & nv.age.notna().values
o2 = nv[keep].reset_index(drop=True)
X2 = X[np.flatnonzero(keep)]
flag_rte = (o2.rte >= 1).values
flag_sox4 = np.asarray(X2[:, col("SOX4")].todense()).ravel() >= 1
q = np.zeros(len(o2), int)
for _, idx in o2.groupby("donor").indices.items():
    rk = np.argsort(np.argsort(o2.tot.values[idx], kind="stable"), kind="stable")
    q[idx] = (rk * 5) // len(idx)
codes, uniq = pd.factorize(o2.donor.values + "|" + q.astype(str))
S = len(uniq)
strat_donor = pd.Series(uniq).str.split("|").str[0].values
B = X2.copy()
B.data = (B.data > 0).astype(np.float32)
B.eliminate_zeros()
det = np.asarray(B.astype(np.float64).mean(0)).ravel()  # float64 mean; a float32 sparse mean accumulates rounding error


def strata_counts(flag, cols):
    P = sp.csr_matrix((np.ones(flag.sum(), np.float32), (codes[flag], np.flatnonzero(flag))), shape=(S, len(flag)))
    Q = sp.csr_matrix((np.ones((~flag).sum(), np.float32), (codes[~flag], np.flatnonzero(~flag))), shape=(S, len(flag)))
    Bc = B[:, cols]
    A = np.asarray((P @ Bc).todense(), dtype=np.float64)
    C = np.asarray((Q @ Bc).todense(), dtype=np.float64)
    n1 = np.asarray(P.sum(1)).ravel()[:, None].astype(np.float64)
    n0 = np.asarray(Q.sum(1)).ravel()[:, None].astype(np.float64)
    return A, C, n1, n0


def mh_tables(flag, cols):
    A, C, n1, n0 = strata_counts(flag, cols)
    Nn = n1 + n0
    return A * (n0 - C) / Nn, (n1 - A) * C / Nn


NULL_DRAWS = 1000
don_codes, don_uniq = pd.factorize(strat_donor)


def donor_null(flag, seed):
    """Share of defined donors with a positive LRRN3 odds ratio when LRRN3-positive cells are reassigned at random
    within each stratum (hypergeometric with the stratum margins fixed); one value per draw."""
    A, C, n1, n0 = (np.rint(x[:, 0]).astype(np.int64) for x in strata_counts(flag, [iL]))
    K, Nn = A + C, n1 + n0
    rng = np.random.default_rng(seed)
    out = np.empty(NULL_DRAWS)
    for b in range(NULL_DRAWS):
        a = rng.hypergeometric(K, Nn - K, n1)
        c = K - a
        nm = np.bincount(don_codes, a * (n0 - c) / Nn, minlength=len(don_uniq))
        dn = np.bincount(don_codes, (n1 - a) * c / Nn, minlength=len(don_uniq))
        ok = (nm > 0) & (dn > 0)
        out[b] = (nm[ok] > dn[ok]).mean()
    return out


def mh(flag, cols):
    num, den = mh_tables(flag, cols)
    return np.log(num.sum(0) / den.sum(0))


codet = dict(n_cells_all=N, n_donors_all=int(o.donor.nunique()), n_naive_cd4=int(is4.sum()),
             n_donors=int(o2.donor.nunique()), n_cells=len(o2), frac_rte_pos=float(flag_rte.mean()),
             frac_lrrn3_det=float(det[iL]))
for fname, flag in [("rte5", flag_rte), ("sox4", flag_sox4)]:
    num, den = mh_tables(flag, [iL])
    codet[f"logor_{fname}"] = float(np.log(num.sum() / den.sum()))
    dd_ = pd.DataFrame({"d": strat_donor, "num": num[:, 0], "den": den[:, 0]}).groupby("d").sum()
    ok = (dd_.num > 0) & (dd_.den > 0)
    dl = np.log(dd_.num[ok] / dd_.den[ok])
    codet[f"donors_defined_{fname}"] = int(ok.sum())
    codet[f"donors_pos_{fname}"] = int((dl > 0).sum())
    nul = donor_null(flag, 20261230 if fname == "rte5" else 20261231)
    obs_share = float((dl > 0).mean())
    codet[f"null_share_pos_mean_{fname}"] = float(nul.mean())
    codet[f"null_share_pos_lo_{fname}"] = float(np.quantile(nul, 0.025))
    codet[f"null_share_pos_hi_{fname}"] = float(np.quantile(nul, 0.975))
    codet[f"null_share_pos_p_{fname}"] = float((1 + (nul >= obs_share).sum()) / (1 + NULL_DRAWS))
    if fname == "rte5":
        dd_["age"] = o2.groupby("donor").age.first().reindex(dd_.index)
        dd_["logor"] = np.where(ok, np.log(dd_.num.where(ok) / dd_.den.where(ok)), np.nan)
        dd_.to_csv(R / f"{cohort}_donor_codet.tsv", sep="\t", float_format="%.6g")
d0 = det[iL]
cand = np.flatnonzero((det >= 0.5 * d0) & (det <= 2 * d0))
cand = np.array([c for c in cand if sym[c] not in RTE])
Gt = pd.DataFrame({"gene": sym[cand], "det": det[cand], "logor": mh(flag_rte, cand)})
Gt = Gt.sort_values("logor", ascending=False).reset_index(drop=True)
Gt["rank"] = np.arange(1, len(Gt) + 1)
Gt.to_csv(R / f"{cohort}_matched_genes.tsv.gz", sep="\t", index=False, float_format="%.6g",
          compression={"method": "gzip", "mtime": 0})
codet["n_matched"] = len(Gt)
codet["rank_lrrn3"] = int(Gt.loc[Gt.gene == "LRRN3", "rank"].iloc[0])
codet["matched_median_logor"] = float(Gt.logor.median())
pd.Series(codet).to_csv(R / f"{cohort}_codet.tsv", sep="\t", header=False)
print(codet, flush=True)
print("top 10 matched", Gt.head(10)[["gene", "logor"]].round(3).values.tolist(), flush=True)
ref = [g for g in REF if (sym == g).sum() == 1]
pd.DataFrame({"gene": ref, "det": det[[col(g) for g in ref]], "logor": mh(flag_rte, [col(g) for g in ref])}).to_csv(
    R / f"{cohort}_reference_genes.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ readout: donor RTE content
Dn = nv.groupby("donor").agg(n=("lr", "size"), lr=("lr", "sum"), lib=("tot", "sum"), mean_umi=("tot", "mean"),
                             rte_frac=("rte", lambda x: float((x >= 1).mean())))
neg = nv[nv.rte == 0].groupby("donor").agg(lr_neg=("lr", "sum"), lib_neg=("tot", "sum"))
Da = o.groupby("donor").agg(n_all=("lr", "size"), lr_all=("lr", "sum"), lib_all=("tot", "sum"), age=("age", "first"),
                            male=("male", "first"), batch=("batch", lambda x: x.mode().iloc[0]),
                            mean_umi_all=("tot", "mean"))
Da["f4"] = o[o.lab == CFG["n4"]].groupby("donor").size().reindex(Da.index).fillna(0) / Da.n_all
Da["f8"] = o[o.lab == CFG["n8"]].groupby("donor").size().reindex(Da.index).fillna(0) / Da.n_all
D = Da.join(Dn, how="inner").join(neg, how="left")
D = D[(D.n >= 200) & D.age.notna()].copy()
D["y_naive"] = np.log2(D.lr / D.lib * 1e6 + 1)
D["y_naive_rteneg"] = np.log2(D.lr_neg / D.lib_neg * 1e6 + 1)
D["y_pbmc"] = np.log2(D.lr_all / D.lib_all * 1e6 + 1)
D["lncell"] = np.log10(D.n)
D["lncell_all"] = np.log10(D.n_all)
D.to_csv(R / f"{cohort}_donors.tsv", sep="\t", float_format="%.6g")
specs = [("naive", "y_naive", ["rte_frac", "age", "male", "lncell", "mean_umi"]),
         ("naive_rteneg", "y_naive_rteneg", ["rte_frac", "age", "male", "lncell", "mean_umi"]),
         ("naive_no_rte", "y_naive", ["age", "male", "lncell", "mean_umi"]),
         ("pbmc", "y_pbmc", ["rte_frac", "f4", "f8", "age", "male"]),
         ("pbmc_depth", "y_pbmc", ["rte_frac", "f4", "f8", "age", "male", "lncell_all", "mean_umi_all"]),
         ("pbmc_age_only", "y_pbmc", ["age", "male"]),
         ("rte_frac_vs_age", "rte_frac", ["age", "male", "mean_umi"])]
rows = []
for name, y, cov in specs:
    res = ols(D, y, cov, "batch", [c for c in ["rte_frac", "age", "f4", "f8"] if c in cov])
    row = dict(model=name, n_donors=len(D))
    for k, (b, t) in res.items():
        row[f"beta_{k}"], row[f"t_{k}"] = b, t
    rows.append(row)
    print(row, flush=True)
Rt = pd.DataFrame(rows).set_index("model")
att = 1 - Rt.loc["naive", "beta_age"] / Rt.loc["naive_no_rte", "beta_age"]
Rt["age_slope_removed_by_rte"] = np.nan
Rt.loc["naive", "age_slope_removed_by_rte"] = att
Rt.to_csv(R / f"{cohort}_readout.tsv", sep="\t", float_format="%.6g")
print("share of naive CD4 age slope removed by RTE fraction", round(att, 3), "| done sec", round(time.time() - t0),
      flush=True)
