#!/usr/bin/env python3
"""DepMap 24Q4 + CCLE proteomics: does one-copy loss of 3p lower CRBN / VHL mRNA and protein in cancer cell lines,
and how essential are the degrader E3s?

3p status from gene-level relative CN (ploidy-normalised; OmicsCNGene is relative CN, not log-transformed): median relative CN of 3p genes.
  loss: < 0.8; intact: 0.9-1.15; gain: > 1.15; 0.8-0.9 not classified. Thresholds chosen from the bimodal distribution
  (hemizygous loss gives 0.5 in a diploid, 0.67 in a triploid and 0.75 in a tetraploid line).
Within-lineage effects: OLS  y ~ loss + C(OncotreeLineage)  on loss + intact lines.
Calibration: the same model for every expressed 3p gene (mean log2(TPM+1) >= 1) gives the null distribution of dosage
effects; CRBN and VHL are placed in it. VHL models exclude clear-cell renal lines and lines with damaging VHL mutations.
Proteomics: Nusinow et al. 2020 normalised TMT abundances (relative, log2); replicate profiles averaged per line.
CRISPR: Chronos gene effect; 'dependent' = effect < -0.5.
Outputs: DATA/degraders-on-3p/intermediate/depmap_lines.tsv (per line); results/depmap_3p_gene_effects.tsv,
results/depmap_receptor_crispr.tsv (CRISPR gene effects of nine E3 receptors per line, for Fig. S1D), numbers_depmap.json
"""
import json, os
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results"
X = DATA / "degraders-on-3p" / "extract"
DEP = PUBLIC / "data" / "depmap_24q4"
os.makedirs(RES, exist_ok=True)
INT = DATA / "degraders-on-3p" / "intermediate"  # per-sample tables (not in the repository)
os.makedirs(INT, exist_ok=True)

model = pd.read_csv(f"{DEP}/Model.csv").set_index("ModelID")
arm = pd.read_csv(f"{X}/depmap_arm_cn.tsv", sep="\t", index_col=0)
cn = pd.read_csv(f"{X}/depmap_cn_sel.tsv", sep="\t", index_col=0)
ex = pd.read_csv(f"{X}/depmap_expr_chr3_sel.tsv", sep="\t", index_col=0)
cr = pd.read_csv(f"{X}/depmap_crispr_sel.tsv", sep="\t", index_col=0)
mut = pd.read_csv(f"{X}/depmap_mut_sel.tsv", sep="\t", index_col=0)
genes = pd.read_csv(f"{X}/genes.tsv", sep="\t")
p3 = set(genes.loc[(genes.arm == "3p") & (genes.gene_type == "protein_coding"), "symbol"])

d = pd.DataFrame({"cn3p": arm["3p"]})
d["lineage"] = model.OncotreeLineage.reindex(d.index)
d["subtype"] = model.OncotreeSubtype.reindex(d.index)
d["primary_disease"] = model.OncotreePrimaryDisease.reindex(d.index)
d["ccle"] = model.CCLEName.reindex(d.index)
d["status"] = np.select([d.cn3p < 0.8, (d.cn3p >= 0.9) & (d.cn3p <= 1.15), d.cn3p > 1.15], ["loss", "intact", "gain"], "between")
d["ccrcc"] = d.subtype.fillna("").str.contains("Clear Cell", case=False) & d.lineage.eq("Kidney")
d["vhl_mut"] = mut["VHL"].reindex(d.index).fillna(0) > 0 if "VHL" in mut.columns else False
for g in ["CRBN", "VHL", "DCAF1"]:
    d[f"cn_{g}"] = cn[g].reindex(d.index)
for g in ["CRBN", "VHL", "DCAF1", "DCAF15", "DCAF16", "KEAP1", "DDB1", "KLHDC2", "FEM1B", "RNF114", "DCAF11", "CUL2", "CUL4A", "CUL4B"]:
    if g in ex.columns:
        d[f"rna_{g}"] = ex[g].reindex(d.index)
    if g in cr.columns:
        d[f"crispr_{g}"] = cr[g].reindex(d.index)

# --- CCLE proteomics
pr = pd.read_csv(f"{X}/ccle_prot_chr3_sel.tsv", sep="\t")
qcols = [c for c in pr.columns if "_TenPx" in c and not c.endswith("_Peptides")]
ccle2model = {v: k for k, v in model.CCLEName.dropna().items()}
prot = {}
for g in ["CRBN", "VHL", "DCAF1", "VPRBP", "DCAF15", "DCAF16", "KEAP1", "KLHDC2", "DDB1"]:
    rows = pr[pr.Gene_Symbol == g]
    if rows.empty:
        continue
    # canonical isoform row if present, else the first
    r = rows[~rows.Protein_Id.str.contains("-")]
    r = (r if len(r) else rows).iloc[0]
    s = pd.Series({c: r[c] for c in qcols}, dtype=float)
    s.index = [c.rsplit("_TenPx", 1)[0] for c in s.index]
    s = s.groupby(level=0).mean()
    s.index = s.index.map(lambda c: ccle2model.get(c))
    s = s[s.index.notna()]
    prot["DCAF1" if g == "VPRBP" else g] = s.groupby(level=0).mean()
for g, s in prot.items():
    d[f"prot_{g}"] = s.reindex(d.index)
d.to_csv(f"{INT}/depmap_lines.tsv", sep="\t")
# CRISPR gene effects of degrader E3 receptors per line, for Fig. S1D
d[[c for c in d.columns if c in {f"crispr_{g}" for g in ["VHL", "KEAP1", "DCAF15", "FEM1B", "RNF114", "DCAF11", "CRBN",
                                                         "DCAF16", "KLHDC2"]}]].to_csv(f"{RES}/depmap_receptor_crispr.tsv", sep="\t")

nums = {}
nums["depmap_models_cn"] = int(d.cn3p.notna().sum())
nums["depmap_3p_status_counts"] = {k: int(v) for k, v in d.status.value_counts().items()}
nums["depmap_3p_loss_frac"] = round(float((d.status == "loss").mean()), 3)
lin_loss = d.groupby("lineage").apply(lambda x: pd.Series({"n": len(x), "loss_frac": (x.status == "loss").mean()}))
lin_loss = lin_loss[lin_loss.n >= 30].sort_values("loss_frac", ascending=False)
nums["depmap_3p_loss_by_lineage_top"] = {k: {"n": int(v.n), "loss_frac": round(float(v.loss_frac), 3)} for k, v in lin_loss.head(8).iterrows()}
print(lin_loss.round(3).head(12).to_string())


def lineage_effect(df, ycol, min_lineage=5):
    x = df[df.status.isin(["loss", "intact"])].dropna(subset=[ycol, "lineage"]).copy()
    # keep lineages with both groups represented
    ok = x.groupby("lineage").status.agg(lambda s: (s == "loss").sum() >= 2 and (s == "intact").sum() >= 2)
    x = x[x.lineage.isin(ok[ok].index)]
    x = x[x.groupby("lineage").lineage.transform("size") >= min_lineage].reset_index()
    x.index = x.index.astype(object)
    x["loss"] = (x.status == "loss").astype(float)
    x["lineage"] = x.lineage.astype(object)
    x = x.rename(columns={ycol: "y"})
    f = smf.ols("y ~ loss + C(lineage)", data=x).fit()
    ci = f.conf_int().loc["loss"]
    return {"effect": float(f.params["loss"]), "ci": [float(ci[0]), float(ci[1])], "p": float(f.pvalues["loss"]),
            "n": int(len(x)), "n_loss": int(x.loss.sum()), "n_lineages": int(x.lineage.nunique())}


def fmt(r):
    return {"effect_log2": round(r["effect"], 3), "ci": [round(v, 3) for v in r["ci"]], "p": float(f"{r['p']:.2e}"),
            "n": r["n"], "n_loss": r["n_loss"], "n_lineages": r["n_lineages"]}


nonrcc = d[~d.ccrcc & ~d.vhl_mut]
res = {}
for g in ["CRBN", "VHL", "DCAF1", "DCAF15", "DCAF16", "KEAP1", "KLHDC2", "DDB1"]:
    base = nonrcc if g == "VHL" else d
    if f"rna_{g}" in d:
        res[f"rna_{g}"] = fmt(lineage_effect(base, f"rna_{g}"))
    if f"prot_{g}" in d:
        res[f"prot_{g}"] = fmt(lineage_effect(base, f"prot_{g}"))
nums["depmap_loss_effects"] = res
print(json.dumps(res, indent=1))

# continuous dosage: mRNA vs log2 gene relative CN within lineage (CRBN, VHL), non-amplified range
for g in ["CRBN", "VHL"]:
    base = nonrcc if g == "VHL" else d
    x = base.dropna(subset=[f"rna_{g}", f"cn_{g}", "lineage"]).copy()
    x = x[(x[f"cn_{g}"] > 0.2) & (x[f"cn_{g}"] < 2)].reset_index()
    x.index = x.index.astype(object)
    x["lcn"] = np.log2(x[f"cn_{g}"])
    x["lineage"] = x.lineage.astype(object)
    x = x.rename(columns={f"rna_{g}": "y"})
    f = smf.ols("y ~ lcn + C(lineage)", data=x).fit()
    nums[f"depmap_{g}_rna_slope_per_log2cn"] = round(float(f.params["lcn"]), 3)
    nums[f"depmap_{g}_rna_slope_p"] = float(f"{f.pvalues['lcn']:.2e}")
    nums[f"depmap_{g}_rna_slope_n"] = int(len(x))

# calibration: loss effect on every expressed 3p gene
expressed = [g for g in ex.columns if g in p3 and ex[g].mean() >= 1.0]
rows = []
xx = d[d.status.isin(["loss", "intact"])].dropna(subset=["lineage"]).copy()
okl = xx.groupby("lineage").status.agg(lambda s: (s == "loss").sum() >= 2 and (s == "intact").sum() >= 2)
xx = xx[xx.lineage.isin(okl[okl].index)]
xx = xx[xx.groupby("lineage").lineage.transform("size") >= 5]
E = ex.reindex(index=xx.index, columns=expressed)
L = (xx.status == "loss").astype(float).values
# lineage-demean both sides (equivalent to OLS with lineage fixed effects)
lin = xx.lineage.values
Ed = E - E.groupby(lin).transform("mean")
Ld = L - pd.Series(L, index=xx.index).groupby(lin).transform("mean").values
for g in expressed:
    y = Ed[g].values
    ok = ~np.isnan(y)
    b = np.sum(Ld[ok] * y[ok]) / np.sum(Ld[ok] ** 2)
    rows.append({"gene": g, "loss_effect": b, "mean_expr": float(E[g].mean())})
ge = pd.DataFrame(rows).sort_values("loss_effect")
ge.to_csv(f"{RES}/depmap_3p_gene_effects.tsv", sep="\t", index=False)
nums["depmap_3p_expressed_genes"] = int(len(ge))
nums["depmap_3p_genes_median_loss_effect"] = round(float(ge.loss_effect.median()), 3)
for g in ["CRBN", "VHL", "DCAF1"]:
    if g in set(ge.gene):
        v = float(ge.set_index("gene").loss_effect[g])
        nums[f"depmap_{g}_loss_effect_percentile_among_3p"] = round(float((ge.loss_effect < v).mean()), 3)
        nums[f"depmap_{g}_loss_effect_allines_fe"] = round(v, 3)
print("3p genes", len(ge), "median", ge.loss_effect.median())

# CRISPR essentiality
ess = {}
for g in ["CRBN", "VHL", "DCAF1", "DCAF15", "DCAF16", "KEAP1", "KLHDC2", "FEM1B", "RNF114", "DCAF11", "DDB1", "CUL2", "CUL4A", "CUL4B"]:
    c = f"crispr_{g}"
    if c not in d:
        continue
    s = d[c].dropna()
    ess[g] = {"n": int(len(s)), "median": round(float(s.median()), 3), "frac_lt_-0.5": round(float((s < -0.5).mean()), 3)}
nums["depmap_crispr"] = ess
s = d.loc[~d.ccrcc & ~d.vhl_mut, "crispr_VHL"].dropna()
nums["depmap_crispr_VHL_nonccrcc"] = {"n": int(len(s)), "median": round(float(s.median()), 3), "frac_lt_-0.5": round(float((s < -0.5).mean()), 3)}
s = d.loc[d.ccrcc | d.vhl_mut, "crispr_VHL"].dropna()
nums["depmap_crispr_VHL_ccrcc_or_mut"] = {"n": int(len(s)), "median": round(float(s.median()), 3)}
# is VHL dependency different with one 3p copy?
r = lineage_effect(nonrcc, "crispr_VHL")
nums["depmap_crispr_VHL_loss_vs_intact"] = fmt(r)
r = lineage_effect(d, "crispr_CRBN")
nums["depmap_crispr_CRBN_loss_vs_intact"] = fmt(r)
print(json.dumps(ess, indent=1))
nums["depmap_ccrcc_lines"] = int(d.ccrcc.sum())
nums["depmap_vhl_mut_lines"] = int(d.vhl_mut.sum())
json.dump(nums, open(f"{RES}/numbers_depmap.json", "w"), indent=1)
print(json.dumps({k: v for k, v in nums.items() if k not in ("depmap_loss_effects", "depmap_crispr")}, indent=1))
