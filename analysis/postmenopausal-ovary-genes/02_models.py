"""Per-gene age models in GTEx v8 ovary, separately in donors aged 20-49 and 50-79.

Models (log2(TPM + 1) ~ age bracket midpoint + ...):
  cov    RIN, ischemic time, Hardy scale, collection center
  nocov  age only
  comp   cov + expression batches with >= 5 samples + ten cell-compartment marker composites
Primary test: genes chosen by their age t in donors 20-49 only (top 15, 50, 200 among genes with median TPM >= 1),
then the share with a positive age t in donors 50-79, against the share among all such genes. Genes rise and fall
together, so the P value comes from N_PERM permutations of the age brackets among the donors of the selection group
(covariates fixed, every gene refitted), which keep the correlation between genes; the one-sided binomial P, which
treats genes as independent, is also stored.
Named genes: those in the top 15 by age t in donors 20-49 under all three models (donors 20-49 only).
Also: follicle marker scores against age in each half, the named genes, genome-wide pre/post agreement.
"""
import hashlib
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import (BRACKETS, FOLLICLE, GTEX, MODELS, NAMED_K, OVARY_TPM, RES, age_t, compartment_scores,
                    design, donors, load_tpm, zscore_rows)

N_PERM, PERM_CHUNK, PERM_SEED = 10000, 1000, 0


def perm_age_t(Yg, X, ages):
    """Age t of every gene (rows of Yg) for each row of ages (permutations x samples), with the other columns of X
    fixed; Frisch-Waugh form of age_t, so one matrix product per chunk of permutations."""
    Q, _ = np.linalg.qr(X[:, [0] + list(range(2, X.shape[1]))])
    RY = Yg.T - Q @ (Q.T @ Yg.T)
    E = ages - (ages @ Q) @ Q.T
    ee = (E ** 2).sum(1)[:, None]
    num = E @ RY
    dof = X.shape[0] - np.linalg.matrix_rank(X)
    rss = (RY ** 2).sum(0)[None, :] - num ** 2 / ee
    return (num / ee) / np.sqrt(rss / dof / ee)


ov = donors()
tpm, sym = load_tpm(ov)
med = tpm.median(axis=1)
lg_all = np.log2(tpm + 1)
lg = lg_all[med >= 0.05]                       # genes modeled (low-expression genes kept so every named gene can be reported)
univ = med[lg.index] >= 1.0                    # selection universe: median TPM >= 1
comp = compartment_scores(lg_all, sym)
halves = {"all": ov, "pre": ov[ov.age_mid < 50], "post": ov[ov.age_mid >= 50]}
out = {"n_ovary_tpm_columns": len(pd.read_csv(OVARY_TPM, sep="\t", nrows=0).columns) - 2, "n_donors": len(ov), "n_pre": len(halves["pre"]), "n_post": len(halves["post"]),
       "n_genes_modelled": int(len(lg)), "n_universe": int(univ.sum()),
       "age_brackets": ov.AGE.value_counts().sort_index().to_dict()}

T = {}
for m in MODELS:
    for h, df in halves.items():
        X = design(df, m, comp)
        t, b, dof = age_t(lg[df.index].values, X)
        T[(m, h)] = pd.Series(t, index=lg.index)
        out.setdefault("dof", {})[f"{m}_{h}"] = int(dof)
        print(f"model {m} half {h}: n={len(df)} design columns={X.shape[1]} dof={dof}")
tt = pd.DataFrame({f"{m}_{h}": T[(m, h)] for (m, h) in T})
tt.insert(0, "symbol", sym[lg.index])
tt.insert(1, "median_tpm", med[lg.index].round(4))
tt.insert(2, "universe", univ.values)
tt.sort_index().to_csv(RES / "gene_age_t.tsv.gz", sep="\t", float_format="%.5g",
                       compression={"method": "gzip", "mtime": 0})

# --- primary test: selection in 20-49, test in 50-79 (and the reverse, as a check of symmetry) ---
sel = {}
rng = np.random.default_rng(PERM_SEED)
Yu = {h: lg.loc[univ[univ].index, halves[h].index].values for h in ("pre", "post")}
for m in MODELS:
    pre, post = T[(m, "pre")][univ], T[(m, "post")][univ]
    for h in ("pre", "post"):   # the permutation form reproduces the observed t statistics
        X = design(halves[h], m, comp)
        chk = perm_age_t(Yu[h], X, halves[h].age_mid.values[None, :].astype(float))[0]
        if not np.allclose(chk, T[(m, h)][univ].values, atol=1e-8):
            raise RuntimeError(f"permutation t differs from age_t for {m} {h}")
    r = stats.spearmanr(pre, post)
    d = {"genomewide_rho": float(r.statistic), "genomewide_p": float(r.pvalue)}
    for name, a, b, ha in (("pre_to_post", pre, post, "pre"), ("post_to_pre", post, pre, "post")):
        bg = float((b > 0).mean())
        d[f"{name}_background"] = bg
        X, df = design(halves[ha], m, comp), halves[ha]
        bpos = b.values > 0
        null = {k: [] for k in (15, 50, 200)}
        for s0 in range(0, N_PERM, PERM_CHUNK):
            P = np.array([rng.permutation(df.age_mid.values) for _ in range(min(PERM_CHUNK, N_PERM - s0))], dtype=float)
            tp = perm_age_t(Yu[ha], X, P)
            for k in null:
                null[k].append(bpos[np.argpartition(-tp, k, axis=1)[:, :k]].sum(1))
        null = {k: np.concatenate(v) for k, v in null.items()}
        for k in (15, 50, 200):
            top = a.sort_values(ascending=False, kind="mergesort").index[:k]
            npos = int((b[top] > 0).sum())
            d[f"{name}_top{k}_pos"] = npos
            d[f"{name}_top{k}_p"] = float(stats.binomtest(npos, k, bg, alternative="greater").pvalue)
            d[f"{name}_top{k}_perm_p"] = float((1 + (null[k] >= npos).sum()) / (N_PERM + 1))
            d[f"{name}_top{k}_perm_null_mean"] = float(null[k].mean())
            if k == 15:
                d[f"{name}_top15"] = [{"gene_id": g, "symbol": sym[g], "t_sel": float(a[g]), "t_test": float(b[g])}
                                      for g in top]
    sel[m] = d
    print(m, {k: v for k, v in d.items() if not k.endswith("top15")})
out["selection"] = sel
out["n_perm"] = N_PERM

# --- named genes: in the top NAMED_K by age t in donors 20-49 under every model (selection uses donors 20-49 only) ---
first = pd.Series(sym.index, index=sym.values)
first = first[~first.index.duplicated()]
tops = [set(T[(m, "pre")][univ].sort_values(ascending=False, kind="mergesort").index[:NAMED_K]) for m in MODELS]
named_ids = sorted(set.intersection(*tops), key=lambda g: (-T[("cov", "pre")][g], g))
assert len(named_ids) > 0 and sym[named_ids].is_unique, "named genes empty or symbols not unique"
NAMED = {sym[g]: g for g in named_ids}
out["named_genes"] = list(NAMED)
out["named_rule"] = f"top {NAMED_K} by age t in donors 20-49 under all of {MODELS}; ordered by age t (cov, 20-49)"
print("named genes:", out["named_genes"])
named = {}
for g, gid in NAMED.items():
    row = {"gene_id": gid, "median_tpm": float(med[gid])}
    for m in MODELS:
        for h in ("all", "pre", "post"):
            row[f"{m}_{h}"] = float(T[(m, h)][gid])
        for h in ("pre", "post"):
            u = T[(m, h)][univ]
            row[f"{m}_{h}_pct"] = float((u < T[(m, h)][gid]).mean())
            row[f"{m}_{h}_rank"] = int((u > T[(m, h)][gid]).sum() + 1)
    named[g] = row
out["named"] = named
# mean log2(TPM + 1) per age bracket for the named genes and follicle scores (figure)
br = []
z = zscore_rows(lg_all)
fol = {k: z.loc[[first[g] for g in gs if g in first.index]].mean(axis=0) for k, gs in FOLLICLE.items()}
for b in BRACKETS:
    ids = ov.index[ov.AGE == b]
    row = {"bracket": b, "n": len(ids)}
    for g, gid in NAMED.items():
        v = lg_all.loc[gid, ids]
        row[f"{g}_mean"], row[f"{g}_se"] = float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v)))
        row[f"{g}_median_tpm"] = float(tpm.loc[gid, ids].median())
    for k, s in fol.items():
        row[f"{k}_mean"], row[f"{k}_se"] = float(s[ids].mean()), float(s[ids].std(ddof=1) / np.sqrt(len(ids)))
    br.append(row)
pd.DataFrame(br).to_csv(RES / "bracket_means.tsv", sep="\t", index=False, float_format="%.5g")

# --- follicle marker scores against age in each half (Spearman) ---
fs = {}
for k, s in fol.items():
    for h, df in halves.items():
        r = stats.spearmanr(df.age_mid, s[df.index])
        fs[f"{k}_{h}"] = {"rho": float(r.statistic), "p": float(r.pvalue)}
out["follicle"] = fs
out["follicle_n_genes"] = {k: len([g for g in gs if g in first.index]) for k, gs in FOLLICLE.items()}

# input fingerprints
out["inputs_sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                        [GTEX / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt",
                         GTEX / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", OVARY_TPM]}
json.dump(out, open(RES / "models.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: out[k] for k in ("n_donors", "n_pre", "n_post", "n_universe", "follicle")}, indent=1))
