"""K562 genome-wide CRISPRi Perturb-seq (Replogle et al. 2022, z-normalized pseudobulk): the ISG score of every
knockdown, the Mediator subunits, positive controls, and a strength-matched comparison.

Per target gene (one row per gene: the guide pair with the most cells):
  isg     mean z over the 10 measured ISGs (z clipped to +/-10), the target's own gene excluded
  isg_rz  robust z-score across genes; rank 1 = highest
  phenotypic  energy-test p-value below Benjamini-Hochberg q 0.05 (the screen's own test of any transcriptional effect)
Strength-matched test, per perturbation (all 11,258 rows of the released table, unclipped z):
  strength  mean absolute z over all measured genes
  among the 10% of perturbations with the highest strength, Mediator subunits (MED-named) with ISG robust z >= 5 versus
  all other perturbations; one-sided Fisher exact test.

Outputs: results/k562_scores.tsv.gz (per gene), results/k562_perturbations.tsv.gz (per perturbation),
results/k562_isg_z.tsv (per-ISG z for Mediator subunits), results/k562_summary.json
"""
import gzip
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, ISG, MEDNAMED, MEDRE, P53, POS, R, TXN, hgnc_map, rz  # noqa: E402

mapsym = hgnc_map()
POSm = {mapsym(x) for x in POS} | set(POS)


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    o = np.argsort(p, kind="mergesort")
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


a = ad.read_h5ad(DL / "gwps" / "K562_gwps_normalized_bulk_01.h5ad")
X0 = np.asarray(a.X)
idx = a.obs.index.astype(str)
gene = np.array([x.split("_")[1] for x in idx])
cols_all = a.var["gene_name"].astype(str).values
sel = [c for c in cols_all if c in set(ISG) | set(P53)]
if len(set(sel)) != len(sel):  # two other genes (TBCE, HSPA14) are listed twice; the scored genes must not be
    raise SystemExit("duplicate ISG or p53 gene names")
isg_cols = [c for c in cols_all if c in set(ISG)]
print("perturbations", X0.shape[0], "measured genes", X0.shape[1], "ISGs measured", len(isg_cols), isg_cols, flush=True)

# ---------------------------------------------------------------- per gene
o = a.obs.copy()
o["gene"] = gene
o["q"] = bh(o["energy_test_p_value"].values)
o["row"] = np.arange(len(o))
o = o.sort_values("num_cells_filtered", ascending=False, kind="mergesort").drop_duplicates("gene")
Xg = pd.DataFrame(np.clip(X0[o.row.values], -10, 10), index=o.gene.values, columns=cols_all)
M = Xg.loc[:, isg_cols].copy()
for g in M.index:
    for s in {g, mapsym(g)}:
        if s in M.columns:
            M.loc[g, s] = np.nan
P = Xg.loc[:, [c for c in cols_all if c in set(P53)]]
d = pd.DataFrame({"isg": M.mean(axis=1), "n_isg": M.notna().sum(axis=1)})
d.index.name = "target"
d["q"] = o.q.values
d["ncells"] = o.num_cells_filtered.values
d["isg_rz"] = rz(d.isg)
d["p53_rz"] = rz(P.mean(axis=1))
d["rank"] = d.isg_rz.rank(ascending=False, method="min").astype(int)
d["sym"] = [mapsym(t) for t in d.index]
d["is_med"] = [bool(MEDRE.match(x)) for x in d.sym]
d["is_pos"] = d.sym.isin(POSm) | d.index.isin(POS)
d["is_txn"] = [bool(TXN.match(x)) for x in d.sym]
d["phenotypic"] = d.q < 0.05
d["strength"] = np.nanmean(np.abs(X0[o.row.values]), axis=1)

med = d[d.is_med].sort_values("isg_rz", ascending=False)
medp, txn, ph = d[d.is_med & d.phenotypic], d[d.is_txn & d.phenotypic], d[d.phenotypic]
pos = d[d.is_pos].sort_values("isg_rz", ascending=False)
nonmed_top = d[~d.is_med].sort_values("isg_rz", ascending=False).head(5)
S = dict(n_perturbations=int(X0.shape[0]), n_genes=int(len(d)), n_phenotypic=int(d.phenotypic.sum()),
         n_isg_measured=len(isg_cols), isg_measured=isg_cols,
         mediator={t: dict(isg_rz=float(r.isg_rz), rank=int(r["rank"]), phenotypic=bool(r.phenotypic),
                           ncells=int(r.ncells)) for t, r in med.iterrows()},
         mediator_phenotypic=dict(n=int(len(medp)), median_rz=float(medp.isg_rz.median()),
                                  mean_pct_among_phenotypic=float((ph.isg_rz.rank(pct=True)[medp.index] * 100).mean())),
         txn_phenotypic=dict(n=int(len(txn)), median_rz=float(txn.isg_rz.median())),
         all_phenotypic_median_rz=float(ph.isg_rz.median()),
         n_other_phenotypic=int((ph.isg_rz.notna() & ~ph.is_med & ~ph.is_txn).sum()),
         n_phenotypic_gt30=int((ph.isg_rz > 30).sum()),
         positive_controls={t: float(v) for t, v in pos.isg_rz.items()},
         n_positive_controls=int(len(pos)), n_positive_controls_ge3=int((pos.isg_rz >= 3).sum()),
         top_nonmediator={t: float(v) for t, v in nonmed_top.isg_rz.items()})
mn = med[med.index.str.match(MEDNAMED.pattern)]
S["n_mediator_named"] = int(len(mn))
print("Mediator (per gene):\n", med[["isg_rz", "rank", "phenotypic", "ncells"]].round(3).to_string(), flush=True)
print("controls", S["positive_controls"], flush=True)
print("Mediator phenotypic", S["mediator_phenotypic"], "txn", S["txn_phenotypic"], "all",
      S["all_phenotypic_median_rz"], "top non-Mediator", S["top_nonmediator"], flush=True)

# per-ISG z for the Mediator subunits (breadth)
Z = M.loc[med.index].copy()
Z.index.name = "target"
S["breadth"] = {t: dict(n=int(Z.loc[t].notna().sum()), n_pos=int((Z.loc[t] > 0).sum())) for t in Z.index}
Z.round(4).to_csv(R / "k562_isg_z.tsv", sep="\t")

# ---------------------------------------------------------------- per perturbation, strength-matched (unclipped z)
isg_p = X0[:, [i for i, c in enumerate(cols_all) if c in set(ISG)]].mean(axis=1)
Xf = np.where(np.isfinite(X0), np.abs(X0), np.nan)
pp = pd.DataFrame({"perturbation": idx, "target": gene, "isg": isg_p, "isg_rz": rz(isg_p),
                   "strength": np.nanmean(Xf, axis=1), "ncells": a.obs.num_cells_filtered.values})
pp["is_med"] = pp.target.str.match(MEDNAMED.pattern)
top = pp[pp.strength >= pp.strength.quantile(0.9)]
a1 = int((top.is_med & (top.isg_rz >= 5)).sum())
b1 = int((top.is_med & (top.isg_rz < 5)).sum())
c1 = int((~top.is_med & (top.isg_rz >= 5)).sum())
d1 = int((~top.is_med & (top.isg_rz < 5)).sum())
f = fisher_exact([[a1, b1], [c1, d1]], alternative="greater")
S["strength_matched"] = dict(n_top=int(len(top)), strength_cut=float(pp.strength.quantile(0.9)),
                             med_ge5=a1, med_lt5=b1, other_ge5=c1, other_lt5=d1,
                             odds_ratio=float(f.statistic), p=float(f.pvalue),
                             n_med_perturbations=int(pp.is_med.sum()),
                             spearman_isg_strength=float(pp[["isg_rz", "strength"]].corr(method="spearman").iloc[0, 1]),
                             top2=pp.sort_values("isg_rz", ascending=False).head(2).target.tolist())
print("strength-matched", S["strength_matched"], flush=True)

with gzip.GzipFile(R / "k562_scores.tsv.gz", "wb", mtime=0) as fh:
    fh.write(d.reset_index().to_csv(sep="\t", index=False, float_format="%.6g").encode())
with gzip.GzipFile(R / "k562_perturbations.tsv.gz", "wb", mtime=0) as fh:
    fh.write(pp.to_csv(sep="\t", index=False, float_format="%.6g").encode())
(R / "k562_summary.json").write_text(json.dumps(S, indent=1))
print("done", flush=True)
