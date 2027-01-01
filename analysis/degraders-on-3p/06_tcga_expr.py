#!/usr/bin/env python3
"""TCGA PanCanAtlas: CRBN / VHL / DCAF1 mRNA in 3p-loss versus 3p-intact tumours within tumour type, gene-level GISTIC
co-deletion, and the clear-cell kidney exception.

3p status: Taylor et al. 2018 arm calls (-1 loss vs 0 neutral; gains and uncalled excluded).
mRNA: EB++ batch-corrected RSEM, log2(x+1). Primary tumours, one per patient.
Models: OLS  y ~ loss + C(type)  and  y ~ loss + purity + C(type) (ABSOLUTE purity); per-type differences for types with
>= 15 tumours in each group. VHL models exclude KIRC and tumours with non-silent VHL mutations (MC3).
Calibration: within-type loss effect for every 3p protein-coding gene with mean log2 expression >= 4.
Outputs to results/: tcga_expr_by_type.tsv, tcga_3p_gene_effects.tsv, tcga_kirc_vhl.tsv, numbers_tcga_expr.json;
per-tumour table tcga_long.tsv goes to DATA/degraders-on-3p/intermediate/
"""
import gzip, json, os, sys
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from importlib import import_module
arms_mod = import_module("02_tcga_arms")

RES = f"{HERE}/results"
X = DATA / "degraders-on-3p" / "extract"
ABS = DATA / "degraders-on-3p" / "dl" / "tcga_absolute" / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
INT = DATA / "degraders-on-3p" / "intermediate"  # per-sample tables (not in the repository)
os.makedirs(INT, exist_ok=True)

arm = arms_mod.load_arm_calls()
arm = arm[arm.st.isin(["01", "03"])].set_index("Sample")
absd = pd.read_csv(ABS, sep="\t").set_index("array")
rna = pd.read_csv(f"{X}/tcga_rna_chr3_sel.tsv.gz", sep="\t", index_col=0)
rna = rna.rename(index={"VPRBP": "DCAF1", "TCEB1": "ELOC", "TCEB2": "ELOB"})
gis = pd.read_csv(f"{X}/tcga_gistic_sel.tsv.gz", sep="\t", index_col=0).rename(index={"VPRBP": "DCAF1"})
mc3 = pd.read_csv(f"{X}/tcga_mc3_sel.tsv.gz", sep="\t", index_col=0)
genes = pd.read_csv(f"{X}/genes.tsv", sep="\t")
p3 = set(genes.loc[(genes.arm == "3p") & (genes.gene_type == "protein_coding"), "symbol"])

samples = sorted(set(arm.index) & set(rna.columns))
d = pd.DataFrame(index=samples)
d["type"] = arm.loc[samples, "Type"]
d["c3p"] = arm.loc[samples, "3p"]
d["purity"] = absd.purity.reindex(samples)
d["ploidy"] = absd.ploidy.reindex(samples)
vm = mc3.loc["VHL"] if "VHL" in mc3.index else pd.Series(dtype=float)
d["vhl_mut"] = vm.reindex(samples)
SEL = ["CRBN", "VHL", "DCAF1", "DCAF15", "DCAF16", "KEAP1", "KLHDC2", "FEM1B", "RNF114", "DCAF11", "DDB1", "MDM2"]
for g in SEL:
    if g in rna.index:
        d[g] = rna.loc[g, samples].astype(float)
d = d[d.c3p.isin([-1, 0])].copy()
d["loss"] = (d.c3p == -1).astype(float)
d.index.name = "sample"
d.to_csv(f"{INT}/tcga_long.tsv", sep="\t")
nums = {"tcga_expr_tumours": int(len(d)), "tcga_expr_loss": int(d.loss.sum()), "tcga_expr_types": int(d.type.nunique())}


def fit(df, g, purity=False):
    x = df.dropna(subset=[g] + (["purity"] if purity else [])).reset_index()
    x.index = x.index.astype(object)
    x["type"] = x["type"].astype(object)
    x = x.rename(columns={g: "y"})
    f = smf.ols("y ~ loss + C(type)" + (" + purity" if purity else ""), data=x).fit()
    ci = f.conf_int().loc["loss"]
    return {"effect_log2": round(float(f.params["loss"]), 3), "ci": [round(float(ci[0]), 3), round(float(ci[1]), 3)],
            "p": float(f"{f.pvalues['loss']:.2e}"), "n": int(len(x)), "n_loss": int(x.loss.sum())}


base_v = d[(d.type != "KIRC") & ~(d.vhl_mut > 0)]
eff = {}
for g in SEL:
    if g not in d:
        continue
    b = base_v if g == "VHL" else d
    eff[g] = {"all": fit(b, g), "purity_adj": fit(b, g, purity=True)}
nums["tcga_loss_effects"] = eff
print(json.dumps({g: eff[g]["all"] for g in eff}, indent=1))

# tumour-cell estimate: interaction with purity (effect extrapolated to purity = 1)
for g in ["CRBN", "VHL", "DCAF1"]:
    b = base_v if g == "VHL" else d
    x = b.dropna(subset=[g, "purity"]).reset_index()
    x.index = x.index.astype(object)
    x["type"] = x["type"].astype(object)
    x = x.rename(columns={g: "y"})
    f = smf.ols("y ~ loss * purity + C(type)", data=x).fit()
    est = f.params["loss"] + f.params["loss:purity"]
    nums[f"tcga_{g}_loss_effect_at_purity1"] = round(float(est), 3)
    nums[f"tcga_{g}_loss_effect_at_purity1_n"] = int(len(x))

# per tumour type
rows = []
for t, x in d.groupby("type"):
    for g in ["CRBN", "VHL", "DCAF1"]:
        xx = x if g != "VHL" else x[~(x.vhl_mut > 0)]
        a, b = xx.loc[xx.loss == 1, g].dropna(), xx.loc[xx.loss == 0, g].dropna()
        if len(a) >= 15 and len(b) >= 15:
            from scipy.stats import mannwhitneyu
            rows.append({"type": t, "gene": g, "n_loss": len(a), "n_intact": len(b),
                         "diff_mean_log2": float(a.mean() - b.mean()), "p_mwu": float(mannwhitneyu(a, b).pvalue)})
bt = pd.DataFrame(rows)
bt.to_csv(f"{RES}/tcga_expr_by_type.tsv", sep="\t", index=False)
print(bt[bt.gene == "CRBN"].round(4).to_string(index=False))
c = bt[bt.gene == "CRBN"]
nums["tcga_CRBN_types_tested"] = int(len(c))
nums["tcga_CRBN_types_lower_in_loss"] = int((c.diff_mean_log2 < 0).sum())
nums["tcga_CRBN_types_lower_p05"] = int(((c.diff_mean_log2 < 0) & (c.p_mwu < 0.05)).sum())
v = bt[(bt.gene == "VHL") & (bt.type != "KIRC")]
nums["tcga_VHL_types_tested_nonKIRC"] = int(len(v))
nums["tcga_VHL_types_lower_in_loss_nonKIRC"] = int((v.diff_mean_log2 < 0).sum())
nums["tcga_CRBN_diff_by_type"] = {r.type: round(r.diff_mean_log2, 3) for r in c.itertuples()}

# calibration over 3p genes
xx = d.copy()
lin = xx["type"].values
L = xx.loss.values
Ld = L - pd.Series(L, index=xx.index).groupby(lin).transform("mean").values
g3 = [g for g in rna.index if g in p3]
R = rna.loc[g3, xx.index].T.astype(float)
R = R.loc[:, R.mean() >= 4]
Rd = R - R.groupby(lin).transform("mean")
ge = pd.DataFrame({"gene": R.columns, "loss_effect": [float(np.nansum(Ld * Rd[g].values) / np.sum(Ld[~np.isnan(Rd[g].values)] ** 2)) for g in R.columns]})
ge.to_csv(f"{RES}/tcga_3p_gene_effects.tsv", sep="\t", index=False)
nums["tcga_3p_genes_n"] = int(len(ge))
nums["tcga_3p_genes_median_loss_effect"] = round(float(ge.loss_effect.median()), 3)
for g in ["CRBN", "VHL", "DCAF1"]:
    if g in set(ge.gene):
        val = float(ge.set_index("gene").loss_effect[g])
        nums[f"tcga_{g}_loss_effect_percentile_among_3p"] = round(float((ge.loss_effect < val).mean()), 3)

# GISTIC gene-level co-deletion
G = gis.loc[["CRBN", "VHL", "DCAF1"]].T.astype(float)
G = G[G.index.str.match(r".*-(01|03)$")]
G = G[~G.index.str[:12].duplicated()]
nums["tcga_gistic_tumours"] = int(len(G))
for g in ["CRBN", "VHL", "DCAF1"]:
    nums[f"tcga_gistic_{g}_loss_frac"] = round(float((G[g] <= -1).mean()), 3)
    nums[f"tcga_gistic_{g}_homdel_frac"] = round(float((G[g] == -2).mean()), 4)
both = ((G.CRBN <= -1) & (G.VHL <= -1))
nums["tcga_gistic_CRBN_loss_with_VHL_loss_frac"] = round(float(both.sum() / (G.CRBN <= -1).sum()), 3)
types = arms_mod.load_arm_calls().set_index("Sample").Type
Gt = G.join(types.rename("type"), how="inner")
hd = Gt.groupby("type").apply(lambda x: pd.Series({"n": len(x), "CRBN_homdel": (x.CRBN == -2).mean(), "VHL_homdel": (x.VHL == -2).mean()}))
nums["tcga_gistic_homdel_by_type_max"] = {"CRBN": [hd.CRBN_homdel.idxmax(), round(float(hd.CRBN_homdel.max()), 4)],
                                          "VHL": [hd.VHL_homdel.idxmax(), round(float(hd.VHL_homdel.max()), 4)]}

# KIRC: VHL mutation and 3p loss
k = arm[arm.Type == "KIRC"].copy()
k["vhl_mut"] = vm.reindex(k.index)
k = k[k.vhl_mut.notna() & k["3p"].notna()]
kt = pd.crosstab(k["3p"] == -1, k.vhl_mut > 0)
kt.to_csv(f"{RES}/tcga_kirc_vhl.tsv", sep="\t")
nums["tcga_kirc_n_mut_and_arm"] = int(len(k))
nums["tcga_kirc_3p_loss_frac"] = round(float((k["3p"] == -1).mean()), 3)
nums["tcga_kirc_vhl_mut_frac"] = round(float((k.vhl_mut > 0).mean()), 3)
nums["tcga_kirc_vhl_mut_and_3p_loss_frac"] = round(float(((k.vhl_mut > 0) & (k["3p"] == -1)).mean()), 3)
json.dump(nums, open(f"{RES}/numbers_tcga_expr.json", "w"), indent=1)
print(json.dumps({k_: v_ for k_, v_ in nums.items() if k_ != "tcga_loss_effects"}, indent=1))
