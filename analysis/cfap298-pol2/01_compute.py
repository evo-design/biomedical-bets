#!/usr/bin/env python3
"""Step 01: CFAP298 co-dependency with RNA polymerase II, its assembly factors and other essential machines.

(a) Project Score, DEMETER2 RNAi and DepMap 26Q1: mean r of CFAP298 with each reference set against 1,000 random
    sets matched gene by gene on mean-effect decile (seed 128, one generator shared in this order).
(b) Peer rank in Project Score and DepMap 26Q1: every gene's mean r with each set; CFAP298's rank among genes in its
    own mean-effect decile.
(c) Exploratory: K562 genome-wide CRISPRi Perturb-seq (Replogle et al. 2022, pseudobulk z-normalised profiles): Pearson r
    of the CFAP298 knockdown profile with every perturbation; one knockdown per gene (the one with the most changed
    genes); set z against random genes matched on phenotype strength (Anderson-Darling DE-gene count decile, genes in
    any reference set excluded; 2,000 draws, seed 1); peer rank among perturbations in CFAP298's DE-count decile.
(d) OpenCell (HEK293T endogenous-tag pull-downs): rows that involve CFAP298 (C21ORF59).
"""
import json

import anndata as ad
import numpy as np
import pandas as pd

from common import DL, PEER_SETS_CRISPR, PSEQ_SETS, Q, RES, SETS, corr_all, demeter2, depmap26q1, projectscore

RES.mkdir(exist_ok=True)
out = {}

# ------------------------------------------------------------------ (a) set co-dependency, decile-matched null
rng = np.random.default_rng(128)
allset = set().union(*SETS.values())
rows, partner_r, mats = [], {}, {}
for name, loader in [("ProjectScore", projectscore), ("DEMETER2", demeter2), ("DepMap26Q1", depmap26q1)]:
    M = loader()
    mats[name] = M
    x = M.loc[Q].values
    out[f"{name}_n_genes"], out[f"{name}_n_lines"] = int(M.shape[0]), int(M.shape[1])
    out[f"{name}_mean_effect"] = float(np.nanmean(x))
    out[f"{name}_n_lines_query"] = int(np.sum(~np.isnan(x)))
    print(f"== {name}: {M.shape[0]} genes x {M.shape[1]} lines; {Q} mean effect {np.nanmean(x):.4f} "
          f"({np.sum(~np.isnan(x))} lines)", flush=True)
    rq = corr_all(M, x).drop(Q)
    partner_r[name] = rq
    means = pd.Series(np.nanmean(M.values, 1), index=M.index)
    dec = pd.qcut(means.rank(method="first"), 10, labels=False)
    out[f"{name}_query_decile"] = int(dec[Q])
    pools = {d: [g for g in dec.index[dec == d] if g != Q and not np.isnan(rq.get(g, np.nan))] for d in range(10)}
    fpools = {d: ([p for p in pools[d] if p not in allset] or pools[d]) for d in range(10)}
    for sname, genes in SETS.items():
        mem = [g for g in genes if g in rq.index and not np.isnan(rq[g])]
        if len(mem) < 3:
            print(f"  WARNING {sname}: only {len(mem)} members measured; skipped", flush=True)
            continue
        obs = rq[mem].mean()
        null = np.empty(1000)
        for i in range(1000):
            pick = [rng.choice(fpools[dec[g]]) for g in mem]
            null[i] = rq[pick].mean()
        p = (1 + (null >= obs).sum()) / 1001
        z = (obs - null.mean()) / null.std()
        rows.append(dict(screen=name, set=sname, n=len(mem), mean_r=obs, null_mean=null.mean(), null_sd=null.std(),
                         z=z, p=p, members=";".join(f"{g}:{rq[g]:.3f}" for g in sorted(mem, key=lambda g: -rq[g]))))
        print(f"  {sname:12s} n {len(mem):2d} mean r {obs:.4f} null {null.mean():.4f} (sd {null.std():.4f}) "
              f"z {z:.2f} p {p:.4f}", flush=True)
    top = rq.sort_values(ascending=False)
    out[f"{name}_top20"] = [[g, round(float(v), 4)] for g, v in top.head(20).items()]
    print("  top 20:", "; ".join(f"{g}:{v:.2f}" for g, v in top.head(20).items()), flush=True)
codep = pd.DataFrame(rows)
codep.to_csv(RES / "codep_sets.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(partner_r).rename_axis("gene").to_csv(RES / "codep_partner_r.tsv", sep="\t", float_format="%.5g")

# ------------------------------------------------------------------ (b) peer rank among genes of similar essentiality
peer_rows = []
for name in ("ProjectScore", "DepMap26Q1"):
    M = mats[name]
    means = pd.Series(np.nanmean(M.values, 1), index=M.index)
    dec = pd.qcut(means.rank(method="first"), 10, labels=False)
    for s in PEER_SETS_CRISPR:
        mem = [g for g in SETS[s] if g in M.index]
        R = np.nanmean(np.vstack([corr_all(M, M.loc[g].values).values for g in mem]), 0)
        R = pd.Series(R, index=M.index).drop(mem)
        peers = R[dec.drop(mem).reindex(R.index) == dec[Q]].dropna()
        pr = int((peers > R[Q]).sum() + 1)
        ar = int((R.dropna() > R[Q]).sum() + 1)
        peer_rows.append(dict(screen=name, set=s, cfap298_mean_r=R[Q], rank_in_decile=pr, n_decile=len(peers),
                              top_pct=100 * pr / len(peers), rank_all=ar, n_all=int(R.notna().sum())))
        print(f"peer {name} {s}: mean r {R[Q]:.4f}; rank {pr} of {len(peers)} same-decile genes "
              f"(top {100 * pr / len(peers):.1f}%); rank {ar} of {R.notna().sum()}", flush=True)
peer = pd.DataFrame(peer_rows)
peer.to_csv(RES / "peer_rank_crispr.tsv", sep="\t", index=False, float_format="%.6g")
del mats

# ------------------------------------------------------------------ (c) exploratory: K562 genome-wide Perturb-seq
a = ad.read_h5ad(DL / "replogle2022" / "K562_gwps_normalized_bulk_01.h5ad")
X = np.asarray(a.X, dtype=np.float64)
fin = np.isfinite(X)
keep_cols = fin.all(axis=0)
if keep_cols.sum() < 0.5 * X.shape[1]:
    raise RuntimeError("more than half of the measured genes have non-finite values")
X = X[:, keep_cols]
out["pseq_n_perturbations"], out["pseq_n_genes_measured"] = int(X.shape[0]), int(X.shape[1])
obs = a.obs.copy()
obs["gene"] = [i.split("_")[1] for i in obs.index]
qn = [i for i in obs.index if f"_{Q}_" in i]
assert len(qn) == 1, qn
qi = obs.index.get_loc(qn[0])
qrow = obs.iloc[qi]
out["pseq_query"] = qn[0]
out["pseq_cells"] = int(qrow["num_cells_filtered"])
out["pseq_fold_expr"] = float(qrow["fold_expr"])
out["pseq_de_genes"] = int(qrow["anderson_darling_counts"])
out["pseq_energy_p"] = float(qrow["energy_test_p_value"])
print("query", qn[0], qrow[["num_cells_filtered", "fold_expr", "anderson_darling_counts", "energy_test_p_value"]].to_dict())
Xc = X - X.mean(axis=1, keepdims=True)
Xc /= np.linalg.norm(Xc, axis=1, keepdims=True)
r = Xc @ Xc[qi]
obs["r"] = r
o2 = obs.drop(index=qn[0]).sort_values("r", ascending=False)
o2["rank"] = np.arange(1, len(o2) + 1)
o2[["gene", "r", "rank", "anderson_darling_counts"]].rename_axis("perturbation").to_csv(
    RES / "pseq_neighbours.tsv", sep="\t", float_format="%.5g")
out["pseq_top10"] = [[g, round(float(v), 4)] for g, v in zip(o2["gene"].head(10), o2["r"].head(10))]
out["pseq_pct_perturbations_fewer_DE"] = float((o2["anderson_darling_counts"] < out["pseq_de_genes"]).mean() * 100)
print("top 15:", "; ".join(f"{g}:{v:.3f}" for g, v in zip(o2["gene"].head(15), o2["r"].head(15))), flush=True)
# One knockdown per gene, the same one in the set z and the peer rank: the knockdown with the most changed genes
# (ties broken by name), chosen without reference to its similarity to CFAP298.
pick = o2.assign(pert=o2.index).sort_values(["anderson_darling_counts", "pert"], ascending=[False, True])
pick = pick.drop_duplicates("gene")
g = pd.DataFrame({"pert": pick["pert"].values, "r": pick["r"].values, "rank": pick["rank"].values,
                  "de": pick["anderson_darling_counts"].values}, index=pick["gene"].values)
print(f"set z: {len(g)} genes, one knockdown each, from {len(o2)} knockdowns", flush=True)
g["dec"] = pd.qcut(g["de"].rank(method="first"), 10, labels=False)
pallset = set().union(*PSEQ_SETS.values())
rng = np.random.default_rng(1)
prow = []
for s, mem in PSEQ_SETS.items():
    m = [x for x in mem if x in g.index]
    if not m:
        print("WARNING: no members of", s, "in the screen", flush=True)
        continue
    om = g.loc[m, "r"].mean()
    decs = g.loc[m, "dec"].values
    # genes in any reference set are excluded from the draws, as in the CRISPR screens
    pools = {d: ([x for x in g.index[g["dec"] == d] if x not in pallset] or list(g.index[g["dec"] == d]))
             for d in set(decs)}
    null = np.array([g.loc[[rng.choice(pools[d]) for d in decs], "r"].mean() for _ in range(2000)])
    p = (1 + (null >= om).sum()) / (1 + len(null))
    prow.append(dict(set=s, n=len(m), mean_r=om, null_mean=null.mean(), null_sd=null.std(),
                     z=(om - null.mean()) / null.std(), p=p, median_DE=int(g.loc[m, "de"].median()),
                     members=";".join(f"{x}:{g.loc[x, 'r']:.3f}(rk{int(g.loc[x, 'rank'])})"
                                      for x in sorted(m, key=lambda x: -g.loc[x, "r"]))))
pz = pd.DataFrame(prow)
print(pz.drop(columns="members").to_string(), flush=True)
pz.to_csv(RES / "pseq_sets.tsv", sep="\t", index=False, float_format="%.6g")
# peer rank among perturbations in CFAP298's DE-count decile (every knockdown of a set member excluded from the peer
# pool); each member enters through the same single knockdown as in the set z
R = Xc @ Xc.T
gene_of = np.array([n.split("_")[1] for n in a.obs.index])
de_all = a.obs["anderson_darling_counts"].values
dq = pd.qcut(pd.Series(de_all).rank(method="first"), 10, labels=False).values
peer_idx = np.where(dq == dq[qi])[0]
pr = []
for s, mem in PSEQ_SETS.items():
    idx = [a.obs.index.get_loc(g.at[x, "pert"]) for x in mem if x in g.index]
    if not idx:
        continue
    pool = [i for i in peer_idx if gene_of[i] not in mem]
    sc = np.nanmean(R[np.ix_(pool, idx)], axis=1)
    cf = float(np.nanmean(R[qi, idx]))
    k = int((sc > cf).sum() + 1)
    pr.append(dict(set=s, cfap298_mean_r=cf, rank_in_DE_decile=k, n_peers=len(pool), top_pct=100 * k / len(pool)))
prd = pd.DataFrame(pr)
print(prd.to_string(), flush=True)
prd.to_csv(RES / "pseq_peer_rank.tsv", sep="\t", index=False, float_format="%.6g")
del R

# ------------------------------------------------------------------ (d) OpenCell rows involving CFAP298
oc = pd.read_csv(DL / "opencell" / "opencell-protein-interactions.csv")
ens = "ENSG00000159079"     # CFAP298
rows_oc = oc[(oc["target_ensg_id"] == ens) | (oc["interactor_ensg_id"] == ens)]
if rows_oc.empty:
    raise RuntimeError("no OpenCell rows for CFAP298")
rows_oc.to_csv(RES / "opencell_cfap298.tsv", sep="\t", index=False)
baits = rows_oc[(rows_oc["interactor_ensg_id"] == ens) & (rows_oc["target_ensg_id"] != ens)]
own = rows_oc[(rows_oc["target_ensg_id"] == ens) & (rows_oc["interactor_ensg_id"] != ens)]
out["opencell_baits_recovering"] = {t: round(float(e), 2) for t, e in zip(baits["target_gene_name"], baits["enrichment"])}
out["opencell_own_bait_partners"] = sorted(own["interactor_gene_name"].tolist())
print("OpenCell baits recovering CFAP298:", out["opencell_baits_recovering"])
print("OpenCell CFAP298 bait partners:", out["opencell_own_bait_partners"])

json.dump(out, open(RES / "numbers_01.json", "w"), indent=1, sort_keys=True)
print("done", flush=True)
