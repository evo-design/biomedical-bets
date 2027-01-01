"""OneK1K blood: how much of the donor-to-donor variation in unspliced RNA fraction follows the 10x pool, and what
happens to its age associations with and without pool and cell-type terms.

Inputs (from 01_join_velocyto.py):    DATA/onek1k-unspliced-pools/stream/onek1k_{cells.parquet,donor_gene.npz,join.json}
                                      PUBLIC/raw/gencode_v44_annotation.gtf.gz (intron length per gene)
Outputs: analysis/onek1k-unspliced-pools/results/onek1k_*.tsv and onek1k_stats.json
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

from common import ols, dummies, bh, gene_t  # noqa: E402

STREAM = DATA / "onek1k-unspliced-pools" / "stream" / "onek1k"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
st = {}

obs = pd.read_parquet(str(STREAM) + "_cells.parquet")
join = json.load(open(str(STREAM) + "_join.json"))
for key in ["experiments", "barcode_rows", "rows_joined", "cxg_cells", "cxg_pools", "cxg_donors",
            "cxg_cells_in_counted_pools", "cxg_donors_in_counted_pools"]:
    st[key] = join[key]
# check of the barcode join: a row joined within its pool should hold the molecules that CELLxGENE counted for that
# cell; the cell with the same barcode in another pool should not
tot = obs["S_total"] + obs["U_total"]
lr_own = np.log2(tot / obs["nCount_RNA"].astype(float))
lr_other = np.log2(tot / obs["nCount_RNA_other_pool"].astype(float))
oth = obs["matched"] & obs["nCount_RNA_other_pool"].notna()  # the same joined barcodes, paired with another pool's cell
for x, nm in [(lr_own[obs["matched"]], "same_pool"), (lr_other[oth], "other_pool")]:
    st[f"join_{nm}_rows"] = int(len(x))
    st[f"join_{nm}_within_half_log2"] = float((x.abs() < 0.5).mean())
    st[f"join_{nm}_log2_ratio_sd"] = float(x.std())
edges = np.round(np.arange(-6, 6.01, 0.1), 2)
hist = pd.DataFrame({"bin_left": edges[:-1],
                     "same_pool": np.histogram(lr_own[obs["matched"]].clip(-5.99, 5.99), edges)[0],
                     "other_pool": np.histogram(lr_other[oth].clip(-5.99, 5.99),
                                                edges)[0]})
hist.to_csv(RES / "onek1k_join_check.tsv", sep="\t", index=False)
obs = obs[obs["matched"] & (obs["is_primary_data"].astype(str) == "True")].copy()
st["cells_kept"] = len(obs)
st["assays"] = sorted(obs["assay"].astype(str).unique().tolist())
st["diseases"] = sorted(obs["disease"].astype(str).unique().tolist())
obs["age"] = pd.to_numeric(obs["age"], errors="coerce")
obs["donor"] = obs["donor_id"].astype(str)
obs["pool"] = obs["pool_number"].astype(str)
obs["ct"] = obs["cell_type"].astype(str)
obs["tot"] = obs["S_total"] + obs["U_total"]
if obs["age"].isna().any():
    raise RuntimeError("joined cells without an age")
st["unspliced_share_all_counts"] = float(obs["U_total"].sum() / obs["tot"].sum())

# ---------------------------------------------------------------- donor table
d = obs.groupby("donor").agg(S=("S_total", "sum"), U=("U_total", "sum"), n=("tot", "size"), age=("age", "first"),
                             sex=("sex", "first"), pool=("pool", "first"), npool=("pool", "nunique"))
d = d.sort_index()
d["sex"] = d["sex"].astype(str)
d["uf"] = 100 * d.U / (d.U + d.S)                       # unspliced share of counts, percent
d["logdepth"] = np.log10((d.U + d.S) / d.n)             # mean counts per cell, log10
st["donors"] = len(d)
st["pools"] = int(d.pool.nunique())
st["donors_in_more_than_one_pool"] = int((d.npool > 1).sum())
st["donors_per_pool_min"] = int(d.pool.value_counts().min())
st["donors_per_pool_max"] = int(d.pool.value_counts().max())
st["age_min"], st["age_max"], st["age_median"] = float(d.age.min()), float(d.age.max()), float(d.age.median())
st["uf_median"] = float(d.uf.median())
st["uf_q25"], st["uf_q75"] = float(d.uf.quantile(0.25)), float(d.uf.quantile(0.75))
st["uf_min"], st["uf_max"] = float(d.uf.min()), float(d.uf.max())

one = np.ones(len(d))
Dp, npn = dummies(d.pool, "pool")
k = len(Dp)
_, r2, df = ols(d.uf.values, [one] + Dp, ["int"] + npn)
F = (r2 / k) / ((1 - r2) / df)
st["pool_r2"], st["pool_F"], st["pool_df1"], st["pool_df2"] = r2, F, k, df
st["pool_p"] = float(stats.f.sf(F, k, df))
_, r2a, dfa = ols(d.age.values, [one] + Dp, ["int"] + npn)
Fa = (r2a / k) / ((1 - r2a) / dfa)
st["age_pool_r2"], st["age_pool_F"], st["age_pool_p"] = r2a, Fa, float(stats.f.sf(Fa, k, dfa))
_, r2d, dfd = ols(d.logdepth.values, [one] + Dp, ["int"] + npn)
st["depth_pool_r2"] = r2d
_, r2ag, _ = ols(d.uf.values, [one, (d.age.values - d.age.mean()) / 50], ["int", "age"])
st["age_only_r2"] = r2ag
st["uf_depth_rho"] = float(stats.spearmanr(d.logdepth, d.uf)[0])

# within-pool share of variance: between-pool and within-pool spread of donor values
pm = d.groupby("pool").uf.transform("mean")
st["uf_within_pool_sd"] = float(np.sqrt(((d.uf - pm) ** 2).sum() / (len(d) - d.pool.nunique())))
st["uf_between_pool_sd"] = float(d.groupby("pool").uf.mean().std(ddof=1))
pl = d.groupby("pool").agg(uf=("uf", "mean"), age=("age", "mean"), logdepth=("logdepth", "mean"), donors=("uf", "size"))
st["pool_mean_age_min"], st["pool_mean_age_max"] = float(pl.age.min()), float(pl.age.max())
st["pool_age_uf_r"] = float(stats.pearsonr(pl.age, pl.uf)[0])
st["pool_age_uf_p"] = float(stats.pearsonr(pl.age, pl.uf)[1])
st["pool_depth_uf_r"] = float(stats.pearsonr(pl.logdepth, pl.uf)[0])
pl.reset_index().to_csv(RES / "onek1k_pools.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- cell-type proportions
ctc = obs.groupby(["donor", "ct"]).size().unstack(fill_value=0).loc[d.index]
prop = ctc.div(ctc.sum(1), axis=0)
order = prop.mean().sort_values(ascending=False)
top = list(order.index[1:16])          # 15 most common types after the reference (the most common type)
st["ct_reference"] = order.index[0]
st["n_ct_props"] = len(top)
st["ct_prop_share_covered"] = float(order.iloc[:16].sum())
CT = [prop[c].values for c in top]

# ---------------------------------------------------------------- donor-level age models
a50 = (d.age.values - d.age.mean()) / 50.0
fem = (d.sex.values == "female").astype(float)
base, nb = [one, a50, fem], ["int", "age50", "female"]
models = [("unadjusted", base, nb),
          ("depth", base + [d.logdepth.values], nb + ["depth"]),
          ("cell_types", base + CT, nb + top),
          ("pool", base + Dp, nb + npn),
          ("pool_cell_types", base + Dp + CT, nb + npn + top),
          ("pool_cell_types_depth", base + Dp + CT + [d.logdepth.values], nb + npn + top + ["depth"])]
rows = []
for name, X, names in models:
    o, r2m, dfm = ols(d.uf.values, X, names, se=True)
    b, t, p, se = o["age50"]
    tc = stats.t.ppf(0.975, dfm)
    rows.append(dict(model=name, beta_pp_per_50y=b, se=se, lo=b - tc * se, hi=b + tc * se, t=t, p=p, df=dfm, r2=r2m))
gm = pd.DataFrame(rows)
gm.to_csv(RES / "onek1k_global_models.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- per-lineage models (donor x cell type)
g = obs.groupby(["donor", "ct"]).agg(S=("S_total", "sum"), U=("U_total", "sum"), n=("tot", "size")).reset_index()
g = g[g.n >= 10]
g["uf"] = 100 * g.U / (g.U + g.S)
g["logdepth"] = np.log10((g.U + g.S) / g.n)
g = g.merge(d[["age", "sex", "pool"]], left_on="donor", right_index=True)
lin = []
cnt = g.ct.value_counts()
for c in sorted(cnt.index, key=lambda x: (-cnt[x], x))[:17]:
    gg = g[g.ct == c].sort_values("donor")
    a = (gg.age.values - gg.age.mean()) / 50
    sx = (gg.sex.values == "female").astype(float)
    on = np.ones(len(gg))
    Dc, nc = dummies(gg.pool, "pool")
    b0 = [on, a, sx, np.log(gg.n.values)]
    n0 = ["int", "age50", "female", "logn"]
    o1 = ols(gg.uf.values, b0, n0)[0]["age50"]
    o2 = ols(gg.uf.values, b0 + [gg.logdepth.values], n0 + ["depth"])[0]["age50"]
    o3 = ols(gg.uf.values, b0 + Dc, n0 + nc)[0]["age50"]
    lin.append(dict(cell_type=c, donors=len(gg), median_uf=float(gg.uf.median()), cells=int(gg.n.sum()),
                    t_unadjusted=o1[1], b_unadjusted=o1[0], t_depth=o2[1], b_depth=o2[0], t_pool=o3[1], b_pool=o3[0]))
lin = pd.DataFrame(lin)
lin.to_csv(RES / "onek1k_lineage_models.tsv", sep="\t", index=False, float_format="%.6g")
st["n_lineages"] = len(lin)
st["bonferroni_t_17"] = float(stats.norm.isf(0.05 / 2 / len(lin)))

# ---------------------------------------------------------------- gene level (donor pseudobulk, all cells)
z = np.load(str(STREAM) + "_donor_gene.npz", allow_pickle=True)
S, U, donors, genes, symbols = z["S"].astype(float), z["U"].astype(float), z["donors"], z["genes"], z["symbols"]
pos = {x: i for i, x in enumerate(donors)}
ix = np.array([pos[x] for x in d.index])
S, U = S[ix], U[ix]
deep = (np.median(S, 0) >= 50) & (np.median(U, 0) >= 10)
st["genes_deep"] = int(deep.sum())
Y = np.log((U[:, deep] + 0.5) / (S[:, deep] + 0.5))
off = np.log((U.sum(1) + 0.5) / (S.sum(1) + 0.5))       # donor-wide unspliced level
gmods = [("unadjusted", [one, a50, fem]),
         ("pool", [one, a50, fem] + Dp),
         ("pool_offset", [one, a50, fem, off] + Dp),
         ("pool_cell_types", [one, a50, fem] + Dp + CT),
         ("pool_offset_cell_types", [one, a50, fem, off] + Dp + CT)]
gl, tcols = [], {}
for name, X in gmods:
    t, p, dfg = gene_t(Y, X)
    q = bh(p)
    tcols[name] = t
    gl.append(dict(model=name, genes=len(t), fdr05=int((q < 0.05).sum()), fdr05_neg=int(((q < 0.05) & (t < 0)).sum()),
                   fdr05_pos=int(((q < 0.05) & (t > 0)).sum()), max_abs_t=float(np.abs(t).max()), df=dfg))
# pool F test per gene
X0 = np.column_stack([one, a50, fem])
X1 = np.column_stack([X0] + Dp)
r0 = ((Y - X0 @ np.linalg.lstsq(X0, Y, rcond=None)[0]) ** 2).sum(0)
r1 = ((Y - X1 @ np.linalg.lstsq(X1, Y, rcond=None)[0]) ** 2).sum(0)
df1 = len(d) - np.linalg.matrix_rank(X1)
Fg = ((r0 - r1) / k) / (r1 / df1)
st["genes_pool_fdr05"] = int((bh(stats.f.sf(Fg, k, df1)) < 0.05).sum())
st["genes_pool_partial_r2_median"] = float(np.median((r0 - r1) / r0))
# within-pool permutation null of max |t| for the fully adjusted model (age shuffled among donors of the same pool)
rng = np.random.default_rng(1)
Xfull = [one, a50, fem, off] + Dp + CT
mx = []
pools = d.pool.values
for it in range(100):
    ap = a50.copy()
    for l in np.unique(pools):
        m = pools == l
        ap[m] = rng.permutation(a50[m])
    Xp = list(Xfull)
    Xp[1] = ap
    t, _, _ = gene_t(Y, Xp)
    mx.append(np.abs(t).max())
mx = np.array(mx)
st["perm_n"] = len(mx)
st["perm_maxabs_t_mean"], st["perm_maxabs_t_sd"] = float(mx.mean()), float(mx.std(ddof=1))
st["perm_maxabs_t_q95"] = float(np.quantile(mx, 0.95))
st["perm_share_ge_observed"] = float((mx >= gl[-1]["max_abs_t"]).mean())
pd.DataFrame(gl).to_csv(RES / "onek1k_gene_models.tsv", sep="\t", index=False, float_format="%.6g")

# positive control: spliced expression (log CPM of spliced counts) with the same adjustments
Ssum = S.sum(1, keepdims=True)
kk = np.median(S, 0) >= 50
L = np.log2(S[:, kk] / Ssum * 1e6 + 1)
pc = []
for name, X in [("pool_cell_types", [one, a50, fem] + Dp + CT), ("unadjusted", [one, a50, fem])]:
    t, p, _ = gene_t(L, X)
    q = bh(p)
    pc.append(dict(model=name, genes=int(kk.sum()), fdr05=int((q < 0.05).sum()), max_abs_t=float(np.abs(t).max())))
pd.DataFrame(pc).to_csv(RES / "onek1k_spliced_control.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- intron length (GENCODE v44)
gtf = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
span, exons = {}, {}
with gzip.open(gtf, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] not in ("gene", "exon"):
            continue
        gid = p[8].split('gene_id "', 1)[1].split('"', 1)[0].split(".")[0]
        s, e = int(p[3]), int(p[4])
        if p[2] == "gene":
            span[gid] = e - s + 1
        else:
            exons.setdefault(gid, []).append((s, e))


def union_len(iv):
    iv = sorted(iv)
    tot, cs, ce = 0, iv[0][0], iv[0][1]
    for s, e in iv[1:]:
        if s > ce + 1:
            tot += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + ce - cs + 1


gd = genes[deep]
intron = np.array([span[x] - union_len(exons[x]) if x in span else np.nan for x in gd], float)
baseline = np.log((U[:, deep].sum(0) + 0.5) / (S[:, deep].sum(0) + 0.5))
okk = np.isfinite(intron) & (intron > 0)
st["intron_genes"] = int(okk.sum())
st["intron_rho"] = float(stats.spearmanr(intron[okk], baseline[okk])[0])
st["intron_rho_poolF"] = float(stats.spearmanr(intron[okk], Fg[okk])[0])
gene_tab = pd.DataFrame({"gene_id": gd, "symbol": symbols[deep], "intron_len": intron, "log_u_over_s": baseline,
                         "pool_F": Fg, **{f"t_age_{m}": tcols[m] for m in tcols}}).sort_values("gene_id")
gene_tab.to_csv(RES / "onek1k_genes.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- tables for figures
d.reset_index()[["donor", "pool", "age", "sex", "n", "uf", "logdepth"]].to_csv(
    RES / "onek1k_donors.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(st, open(RES / "onek1k_stats.json", "w"), indent=1, sort_keys=True)
print(json.dumps(st, indent=1, sort_keys=True))
print(gm.to_string())
print(lin.to_string())
print(pd.DataFrame(gl).to_string())
print(pd.DataFrame(pc).to_string())
