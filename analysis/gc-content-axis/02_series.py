"""Step 02: per-sample GC scores and per-gene patient-control models in each series.

For the five discovery series (three lupus neutrophil, two SSc monocyte) and three held-out lupus neutrophil series:
- per-sample scores: chromosome GC score, within-chromosome gene-GC slope, interferon, steroid-response and granule
  scores, sample median and interquartile range of log2 CPM, library size;
- Hedges g of each score, patients against controls;
- per-gene least squares under four covariate sets (none; base = sample median and IQR, interferon score, XIST and
  series terms; base + GC score; full = base + steroid, granule and GC scores), and the within-chromosome Spearman
  correlation of the gene effects with exon GC.
Writes results/samples.tsv, results/genes/<series>_<model>.tsv and results/series.json.
"""
import numpy as np
import pandas as pd

from common import (FPKM_SERIES, GRANULE, bh, HELDOUT, IFN, LUPUS, RES, SSC, STEROID, chr_gc_score, design, gc_slope, gene_gc,
                    hedges_g, module_z, ols_genes, save_json, symbol_chr, within_chr_rho)

GC = gene_gc()
CHR = symbol_chr()
(RES / "genes").mkdir(parents=True, exist_ok=True)


def covariates(L, g, ex, model):
    ctrl = g == 0
    filt = L[L.mean(axis=1) > 1.0]
    cov = {}
    if model in ("base", "base_gc", "full"):
        cov["s_med"] = np.median(filt.values, axis=0)
        cov["s_iqr"] = np.percentile(filt.values, 75, axis=0) - np.percentile(filt.values, 25, axis=0)
        cov["ifn"] = module_z(L, IFN, ctrl)
        if "XIST" in L.index and L.loc["XIST"].std() > 0.5:
            cov["xist"] = L.loc["XIST"].values
        if ex is not None:
            for c in ("batch_uk", "paediatric", "age"):
                if c in ex.columns and ex[c].nunique() > 1:
                    cov[c] = ex[c].astype(float).values
    if model in ("base_gc", "full"):
        cov["gc"] = chr_gc_score(L, CHR)
    if model == "full":
        cov["steroid"] = module_z(L, STEROID, ctrl)
        cov["granule"] = module_z(L, GRANULE, ctrl)
    return np.column_stack(list(cov.values())) if cov else None, list(cov)


def fit(L, g, ex, model):
    C, names = covariates(L, g, ex, model)
    filt = L[L.mean(axis=1) > 1.0]
    out, dof = ols_genes(filt.values, g, C)
    df = pd.DataFrame(out, columns=["beta", "se", "t", "p"], index=filt.index)
    df.index.name = "gene"
    return df, dof, names


summary, sample_rows = {}, []
for gse in LUPUS + SSC + HELDOUT:
    L, g, ex, raw, lab = design(gse)
    ctrl = g == 0
    sc = {
        "chr_gc_score": chr_gc_score(L, CHR),
        "gc_slope": gc_slope(L, GC),
        "ifn": module_z(L, IFN, ctrl),
        "steroid": module_z(L, STEROID, ctrl),
        "granule": module_z(L, GRANULE, ctrl),
        # library size from raw counts; FPKM series have none
        "log10_lib": np.full(L.shape[1], np.nan) if gse in FPKM_SERIES else np.log10(raw.sum(axis=0).values),
    }
    s = {"n_case": int(g.sum()), "n_ctrl": int(ctrl.sum()), "n_genes_expressed": int((L.mean(axis=1) > 1).sum())}
    for k, v in sc.items():
        if k == "log10_lib" and gse in FPKM_SERIES:
            continue
        s[f"g_{k}"] = hedges_g(v[g == 1], v[ctrl])
    for i, smp in enumerate(L.columns):
        row = {"series": gse, "sample": smp, "group": "case" if g[i] == 1 else "ctrl"}
        row.update({k: float(v[i]) for k, v in sc.items()})
        if ex is not None:
            for c in ("sample_id", "batch_uk", "paediatric", "age", "ifn_class"):
                if c in ex.columns:
                    row[c] = ex.iloc[i][c]
        sample_rows.append(row)
    for model in ("none", "base", "base_gc", "full"):
        df, dof, names = fit(L, g, ex, model)
        df.to_csv(RES / "genes" / f"{gse}_{model}.tsv", sep="\t", float_format="%.6g")
        r, p, n = within_chr_rho(df["beta"], GC)
        s[f"{model}_covariates"] = names
        s[f"{model}_dof"] = int(dof)
        s[f"{model}_rho_within_chr"] = [r, p, n]
        s[f"{model}_n_fdr05"] = int((bh(df["p"].fillna(1).values) < 0.05).sum())
    summary[gse] = s
    print(gse, s["n_case"], s["n_ctrl"], "g chr", round(s["g_chr_gc_score"][0], 3), "g slope",
          round(s["g_gc_slope"][0], 3), "rho base", round(s["base_rho_within_chr"][0], 3), flush=True)

# Lupus series as deposited (same-run and same-person duplicates kept), base and full models, for the meta-analysis
for gse in ("GSE261866", "GSE293224"):
    L, g, ex, raw, lab = design(gse, drop_duplicates=False)
    for model in ("base", "full"):
        df, dof, names = fit(L, g, ex, model)
        df.to_csv(RES / "genes" / f"{gse}_{model}_asdeposited.tsv", sep="\t", float_format="%.6g")
    summary[f"{gse}_asdeposited_n"] = [int(g.sum()), int((g == 0).sum())]

# Negative control: rheumatoid arthritis against the same controls in GSE326777
L, g, ex, raw, lab = design("GSE326777", include=("RA", "ctrl"))
g = (lab == "RA").astype(float).values
summary["GSE326777_RA_vs_ctrl"] = {"n": [int(g.sum()), int((g == 0).sum())],
                                   "g_chr_gc_score": hedges_g(chr_gc_score(L, CHR)[g == 1], chr_gc_score(L, CHR)[g == 0]),
                                   "g_gc_slope": hedges_g(gc_slope(L, GC)[g == 1], gc_slope(L, GC)[g == 0])}
df, dof, names = fit(L, g, ex, "none")
summary["GSE326777_RA_vs_ctrl"]["none_rho_within_chr"] = list(within_chr_rho(df["beta"], GC))
df, dof, names = fit(L, g, ex, "base")
summary["GSE326777_RA_vs_ctrl"]["base_rho_within_chr"] = list(within_chr_rho(df["beta"], GC))

pd.DataFrame(sample_rows).to_csv(RES / "samples.tsv", sep="\t", index=False, float_format="%.6g")
save_json(summary, RES / "series.json")
