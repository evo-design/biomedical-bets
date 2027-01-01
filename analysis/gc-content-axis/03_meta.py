"""Step 03: what the GC axis does to hit lists, which libraries are shared, and the method's controls.

- Random-effects (DerSimonian-Laird) meta-analyses of the per-gene effects: lupus three series (duplicates inside
  each series removed, and as deposited), lupus counted once (GSE326777 + GSE293224), and SSc two series; under the
  base, base + GC score and full covariate sets. For each: hits, the share of the 100 most significant down genes on
  GC-rich chromosomes and, among the 100 most significant down genes with a MANE Select exon GC value, the share in
  the top fifth of exon GC; the within-chromosome correlation of effects with exon GC, and
  a joint regression on exon GC, exon length and chromosome GC.
- Shared libraries: GSE261866 samples whose sample_id appears in GSE326777, the correlation of their log2 CPM, and the
  agreement of per-gene effects between series.
- Controls: label permutations (negative) and a planted GC tilt (positive) for the within-chromosome correlation.
Writes results/meta.json, results/meta/<name>_<model>.tsv, results/gc_bins.tsv, results/permutations.tsv.
"""
import numpy as np
import pandas as pd
from scipy import stats

from common import (AT_RICH_CHR, AUTOSOMES, GC_RICH_CHR, RES, SEED, bh, chromosome_gc, dersimonian_laird, design,
                    gene_gc, load, log_expr, save_json, symbol_chr, within_chr_rho, ols_genes)

GC = gene_gc()
CHR = symbol_chr()
CHRGC = chromosome_gc()
G = RES / "genes"
(RES / "meta").mkdir(parents=True, exist_ok=True)
Q80 = GC["exon_gc"][GC["chr"].isin(AUTOSOMES)].quantile(0.8)


def table(gse, model, deposited=False):
    suffix = "_asdeposited" if deposited else ""
    return pd.read_csv(G / f"{gse}_{model}{suffix}.tsv", sep="\t", index_col=0)


def meta(tabs):
    common_genes = sorted(set.intersection(*[set(t.dropna().index) for t in tabs]))
    B = np.column_stack([t.loc[common_genes, "beta"].values for t in tabs])
    S = np.column_stack([t.loc[common_genes, "se"].values for t in tabs])
    P = np.column_stack([t.loc[common_genes, "p"].values for t in tabs])
    re, se, p, I2 = dersimonian_laird(B, S)
    m = pd.DataFrame({"re": re, "se": se, "p": p, "I2": I2}, index=pd.Index(common_genes, name="gene"))
    for j in range(B.shape[1]):
        m[f"b{j}"] = B[:, j]
        m[f"p{j}"] = P[:, j]
    m["fdr"] = bh(m["p"].values)
    m["same_sign"] = (np.sign(B) == np.sign(B[:, [0]])).all(1)
    m["n_p05"] = (P < 0.05).sum(1)
    m["chr"] = [CHR.get(x) for x in m.index]
    return m.sort_values("p")


def describe(m, k):
    dn = m[m["re"] < 0].head(100)
    gcv = GC["exon_gc"].reindex(m.index)
    dn_gc = m[(m["re"] < 0) & gcv.notna()].head(100)   # the 100 most significant down genes with a MANE exon GC
    out = {
        "n_genes": int(len(m)),
        "n_fdr05": int((m["fdr"] < 0.05).sum()),
        "n_replicated": int(((m["fdr"] < 0.05) & m["same_sign"] & (m["n_p05"] == k)).sum()),
        "frac_I2_zero_among_fdr05": float((m.loc[m["fdr"] < 0.05, "I2"] == 0).mean()) if (m["fdr"] < 0.05).any() else None,
        "top100down_gc_rich_chr": float(dn["chr"].isin(GC_RICH_CHR).mean()),
        "top100down_at_rich_chr": float(dn["chr"].isin(AT_RICH_CHR).mean()),
        "bg_gc_rich_chr": float(m["chr"].isin(GC_RICH_CHR).mean()),
        "bg_at_rich_chr": float(m["chr"].isin(AT_RICH_CHR).mean()),
        "top100down_top_gc_fifth": float((gcv.reindex(dn_gc.index) > Q80).mean()),
        "bg_top_gc_fifth": float((gcv > Q80).sum() / gcv.notna().sum()),
        "rho_within_chr": list(within_chr_rho(m["re"], GC)),
        "rho_chr_gc": list(stats.spearmanr(m["re"], m["chr"].map(CHRGC), nan_policy="omit")),
    }
    d = m[["re"]].join(GC[["exon_gc", "exon_len", "chr"]], how="inner").dropna()
    d = d[d["chr"].isin(AUTOSOMES)]
    X = np.column_stack([np.ones(len(d)), stats.zscore(d["exon_gc"]), stats.zscore(np.log10(d["exon_len"])),
                         stats.zscore(d["chr"].map(CHRGC).values)])
    y = stats.zscore(d["re"].values)
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    se = np.sqrt(np.diag((r ** 2).sum() / (len(y) - 4) * np.linalg.inv(X.T @ X)))
    out["joint_t"] = {"exon_gc": float(b[1] / se[1]), "log_exon_len": float(b[2] / se[2]), "chr_gc": float(b[3] / se[3])}
    out["joint_beta"] = {"exon_gc": float(b[1]), "log_exon_len": float(b[2]), "chr_gc": float(b[3])}
    return out


S = {}
sets = {
    "lupus3": (["GSE326777", "GSE261866", "GSE293224"], False),
    "lupus3_asdeposited": (["GSE326777", "GSE261866", "GSE293224"], True),
    "lupus_once": (["GSE326777", "GSE293224"], False),
    "ssc": (["GSE303431", "GSE196070"], False),
}
for name, (series, dep) in sets.items():
    for model in ("base", "base_gc", "full"):
        if dep and model == "base_gc":
            continue
        tabs = [table(s, model, deposited=(dep and s != "GSE326777")) for s in series]
        m = meta(tabs)
        m.to_csv(RES / "meta" / f"{name}_{model}.tsv", sep="\t", float_format="%.6g")
        S[f"{name}_{model}"] = describe(m, len(series))
        print(name, model, {k: S[f"{name}_{model}"][k] for k in ("n_fdr05", "n_replicated", "top100down_gc_rich_chr",
                                                                   "top100down_top_gc_fifth")}, flush=True)

# Per-series hit lists and GC-rich share of their top-100 down genes
for gse in ["GSE326777", "GSE261866", "GSE293224", "GSE303431", "GSE196070"]:
    for model in ("none", "base", "base_gc", "full"):
        t = table(gse, model).dropna().sort_values("p")
        t["fdr"] = bh(t["p"].values)
        dn = t[t["beta"] < 0].head(100)
        gall = GC["exon_gc"].reindex(t.index)
        # GC-fifth shares are taken over genes with a MANE Select exon GC value: the 100 most significant down (up)
        # genes among them, the FDR hits among them, and all tested genes among them (background).
        dn_gc = t[(t["beta"] < 0) & gall.notna()].head(100)
        up_gc = t[(t["beta"] > 0) & gall.notna()].head(100)
        fifth = lambda idx: float((gall.reindex(idx) > Q80).sum() / gall.reindex(idx).notna().sum())
        hits_dn = t.index[(t["fdr"] < 0.05) & (t["beta"] < 0)]
        hits_up = t.index[(t["fdr"] < 0.05) & (t["beta"] > 0)]
        S[f"{gse}_{model}_series"] = {
            "n_genes": int(len(t)),
            "n_fdr05": int((t["fdr"] < 0.05).sum()),
            "n_fdr05_down": int(len(hits_dn)),
            "n_fdr05_up": int(len(hits_up)),
            "top100down_gc_rich_chr": float(pd.Series([CHR.get(x) for x in dn.index]).isin(GC_RICH_CHR).mean()),
            "bg_gc_rich_chr": float(pd.Series([CHR.get(x) for x in t.index]).isin(GC_RICH_CHR).mean()),
            "top100down_top_gc_fifth": fifth(dn_gc.index),
            "top100up_top_gc_fifth": fifth(up_gc.index),
            "bg_top_gc_fifth": fifth(t.index),
            "fdr_down_top_gc_fifth": fifth(hits_dn) if len(hits_dn) else None,
            "fdr_up_top_gc_fifth": fifth(hits_up) if len(hits_up) else None,
        }
S["gc_q80"] = float(Q80)

# Mean effect by exon-GC bin, per series, for the unadjusted ("none"), base, and base+GC models (Fig. 1B uses "none")
rows = []
for gse in ["GSE326777", "GSE261866", "GSE293224", "GSE303431", "GSE196070"]:
    for model in ("none", "base", "base_gc"):
        t = table(gse, model)[["beta"]].join(GC[["exon_gc", "chr"]], how="inner").dropna()
        t = t[t["chr"].isin(AUTOSOMES)]
        t["bin"] = pd.qcut(t["exon_gc"], 20, labels=False)
        agg = t.groupby("bin").agg(gc=("exon_gc", "median"), beta=("beta", "mean"), n=("beta", "size")).reset_index()
        agg["series"], agg["model"] = gse, model
        rows.append(agg)
pd.concat(rows).to_csv(RES / "gc_bins.tsv", sep="\t", index=False, float_format="%.6g")

# Shared libraries between GSE261866 and GSE326777: sample_id field, count correlation, effect agreement
v326, lab326, ex326, _ = load("GSE326777")
v261, lab261, ex261, _ = load("GSE261866")
ids326 = dict(zip(ex326["sample_id"].astype(str), ex326.index))
shared = [c for c in v261.columns if c in ids326]
genes = v326.index.intersection(v261.index)
l326 = log_expr(v326, "counts").loc[genes]
l261 = log_expr(v261, "counts").loc[genes]
expr = (l326.mean(axis=1) > 1) & (l261.mean(axis=1) > 1)
a, b = l261[expr], l326[expr]
R = np.corrcoef(a.T.values, b.T.values)[:a.shape[1], a.shape[1]:]
R = pd.DataFrame(R, index=a.columns, columns=b.columns)
matched = [float(R.at[c, ids326[c]]) for c in shared]
best_other = [float(R.loc[c].drop(ids326[c]).max()) for c in shared]
unmatched = [c for c in v261.columns if c not in ids326]
S["shared_libraries"] = {
    "n_gse261866": int(v261.shape[1]),
    "n_gse326777": int(v326.shape[1]),
    "n_sample_id_in_gse326777": len(shared),
    "n_distinct_shared": len(set(ids326[c] for c in shared)),
    "unmatched_gse261866": unmatched,
    "unmatched_titles": [str(ex261.at[c, "title"]) for c in unmatched],
    "r_matched_min": min(matched), "r_matched_max": max(matched), "r_best_other_max": max(best_other),
    "n_genes_compared": int(expr.sum()),
    "gse261866_1235188_vs_1235189_identical_genes": int((v261["1235188"] == v261["1235189"]).sum()),
    "gse261866_n_genes": int(v261.shape[0]),
    "shared_case": int(sum(lab261[c] == "case" for c in shared)),
    "shared_ctrl": int(sum(lab261[c] == "ctrl" for c in shared)),
    # the same libraries' groups in the GSE326777 record (all 25 fall among its SLE and control libraries)
    "shared_case_in_gse326777": int(sum(lab326[ids326[c]] == "case" for c in shared)),
    "shared_ctrl_in_gse326777": int(sum(lab326[ids326[c]] == "ctrl" for c in shared)),
}
for model in ("none", "base"):
    eff = {s: table(s, model)["beta"] for s in ["GSE326777", "GSE261866", "GSE293224"]}
    for x, y in (("GSE261866", "GSE326777"), ("GSE293224", "GSE326777"), ("GSE293224", "GSE261866")):
        j = pd.concat([eff[x], eff[y]], axis=1, join="inner").dropna()
        S[f"effect_rho_{model}_{x}_vs_{y}"] = [float(stats.spearmanr(j.iloc[:, 0], j.iloc[:, 1])[0]), int(len(j))]
print(S["shared_libraries"], flush=True)

# Controls for the within-chromosome correlation (no-covariate model)
rng = np.random.default_rng(SEED)
NPERM = 1000


class FastRho:
    """Within-chromosome Spearman correlation of no-covariate gene effects with exon GC, for many label vectors."""

    def __init__(self, Y, genes_):
        G_ = GC.loc[genes_]
        self.code = pd.factorize(G_["chr"])[0]
        self.n = np.bincount(self.code)
        x = G_["exon_gc"].values
        self.xr = stats.rankdata(x - (np.bincount(self.code, x) / self.n)[self.code])
        self.Ys = (Y - Y.mean(1, keepdims=True)) / Y.std(1, ddof=1, keepdims=True)
        self.genes = genes_

    def __call__(self, g):
        gc_ = g - g.mean()
        beta = self.Ys @ gc_ / (gc_ @ gc_)
        e = beta - (np.bincount(self.code, beta) / self.n)[self.code]
        return float(np.corrcoef(stats.rankdata(e), self.xr)[0, 1])


perm_rows = []
for gse in ["GSE326777", "GSE196070", "GSE293224"]:
    L, g, ex, raw, lab = design(gse)
    F = L[L.mean(axis=1) > 1.0]
    keep = [x for x in F.index if x in GC.index and GC.at[x, "chr"] in AUTOSOMES]
    fr = FastRho(F.loc[keep].values, pd.Index(keep))
    obs = fr(g)
    check = within_chr_rho(pd.Series(ols_genes(F.loc[keep].values, g)[0][:, 0], index=keep), GC)[0]
    assert abs(obs - check) < 1e-9, (obs, check)
    null = np.array([fr(rng.permutation(g)) for _ in range(NPERM)])
    S[f"perm_{gse}"] = {"observed": obs, "null_median": float(np.median(null)), "null_q025": float(np.quantile(null, 0.025)),
                        "null_q975": float(np.quantile(null, 0.975)), "null_min": float(null.min()),
                        "n_as_negative": int((null <= obs).sum()), "n_perm": NPERM,
                        "p_one_sided": float((1 + (null <= obs).sum()) / (NPERM + 1)),
                        # two-sided: shuffles at least as extreme in either direction, |null| >= |observed|
                        "n_abs_ge": int((np.abs(null) >= abs(obs)).sum()),
                        "p_two_sided": float((1 + (np.abs(null) >= abs(obs)).sum()) / (NPERM + 1))}
    perm_rows += [{"series": gse, "rho": float(x)} for x in null]
    print(gse, "permutation", S[f"perm_{gse}"], flush=True)
pd.DataFrame(perm_rows).to_csv(RES / "permutations.tsv", sep="\t", index=False, float_format="%.6g")

# Planted positive control: give GSE293224 patients the mean per-sample gene-GC slope difference seen in GSE326777
smp = pd.read_csv(RES / "samples.tsv", sep="\t")
u = smp[smp["series"] == "GSE326777"]
delta = float(u.loc[u["group"] == "case", "gc_slope"].mean() - u.loc[u["group"] == "ctrl", "gc_slope"].mean())
L, g, ex, raw, lab = design("GSE293224")
F = L[L.mean(axis=1) > 1.0]
keep = [x for x in F.index if x in GC.index and GC.at[x, "chr"] in AUTOSOMES]
Gk = GC.loc[keep]
xw = (Gk["exon_gc"] - Gk.groupby("chr")["exon_gc"].transform("mean")).values
Y = F.loc[keep].values + np.outer(xw, g) * delta
fr = FastRho(F.loc[keep].values, pd.Index(keep))
fr_planted = FastRho(Y, pd.Index(keep))
S["planted_GSE293224"] = {"delta_slope_from_GSE326777": delta, "rho_before": fr(g), "rho_after": fr_planted(g)}
print("planted", S["planted_GSE293224"], flush=True)
save_json(S, RES / "meta.json")
