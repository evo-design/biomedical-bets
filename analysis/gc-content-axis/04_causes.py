"""Step 04: what the per-sample GC score follows (interferon score, sequencing block, library size).

Reads results/samples.tsv (step 02). Writes results/causes.json.
"""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

from common import RES, hedges_g, save_json

smp = pd.read_csv(RES / "samples.tsv", sep="\t", dtype={"sample_id": str})
S = {}


def ifn_adjusted(d, score="chr_gc_score"):
    d = d.reset_index(drop=True).copy()
    d["case"] = (d["group"] == "case").astype(float)
    d["y"] = d[score] / d[score].std(ddof=1)
    m = smf.ols("y ~ case + ifn", d).fit()
    return [float(m.params["case"]), float(m.pvalues["case"])]


for gse, d in smp.groupby("series"):
    case, ctrl = d[d["group"] == "case"], d[d["group"] == "ctrl"]
    s = {
        "rho_gc_ifn_cases": list(stats.spearmanr(case["chr_gc_score"], case["ifn"])),
        "rho_gc_ifn_ctrls": list(stats.spearmanr(ctrl["chr_gc_score"], ctrl["ifn"])),
        "rho_slope_ifn_cases": list(stats.spearmanr(case["gc_slope"], case["ifn"])),
        "gc_case_coef_adj_ifn": ifn_adjusted(d),
        "n_case": int(len(case)), "n_ctrl": int(len(ctrl)),
    }
    if d["log10_lib"].notna().all():
        s["rho_gc_loglib_all"] = list(stats.spearmanr(d["chr_gc_score"], d["log10_lib"]))
    else:
        assert d["log10_lib"].isna().all(), gse
    S[gse] = s
    print(gse, {k: (np.round(v, 3).tolist() if isinstance(v, list) else v) for k, v in s.items()}, flush=True)

# GSE149050: interferon-positive and interferon-negative patients against controls
d = smp[smp["series"] == "GSE149050"]
hc = d[d["ifn_class"] == "HC"]
for cls in ("IFNpos", "IFNneg"):
    x = d[d["ifn_class"] == cls]
    S["GSE149050"][f"g_gc_{cls}_vs_ctrl"] = hedges_g(x["chr_gc_score"], hc["chr_gc_score"])
    S["GSE149050"][f"g_ifn_{cls}_vs_ctrl"] = hedges_g(x["ifn"], hc["ifn"])
    S["GSE149050"][f"n_{cls}"] = int(len(x))

# GSE326777: sequencing block = first four digits of the sample_id in the GEO record
d = smp[smp["series"] == "GSE326777"].reset_index(drop=True).copy()
d["block"] = d["sample_id"].astype(str).str[:4]
d["case"] = (d["group"] == "case").astype(float)
tab = pd.crosstab(d["block"], d["group"])
S["GSE326777_blocks"] = {"crosstab": {b: {g: int(tab.at[b, g]) for g in tab.columns} for b in tab.index}}
for score in ("chr_gc_score", "gc_slope"):
    d["y"] = d[score] / d[score].std(ddof=1)
    m1 = smf.ols("y ~ case", d).fit()
    m2 = smf.ols("y ~ case + C(block)", d).fit()
    S["GSE326777_blocks"][score] = {
        "case_coef_alone": [float(m1.params["case"]), float(m1.pvalues["case"])],
        "case_coef_with_block": [float(m2.params["case"]), float(m2.pvalues["case"])],
        "block_F_p": float(m2.compare_f_test(m1)[1]),
        "ctrl_only_block_kruskal_p": float(stats.kruskal(*[x[score].values for _, x in d[d["group"] == "ctrl"].groupby("block")
                                                            if len(x) > 1]).pvalue),
    }
order = sorted(tab.index)
early, late = order[:2], order[-2:]
S["GSE326777_blocks"]["early_blocks"] = early
S["GSE326777_blocks"]["late_blocks"] = late
S["GSE326777_blocks"]["early_n"] = [int(tab.loc[early, "ctrl"].sum()), int(tab.loc[early, "case"].sum())]
S["GSE326777_blocks"]["late_n"] = [int(tab.loc[late, "ctrl"].sum()), int(tab.loc[late, "case"].sum())]
print(S["GSE326777_blocks"], flush=True)

# GSE293224 controls: UK against Thai collection batch
d = smp[(smp["series"] == "GSE293224") & (smp["group"] == "ctrl")]
S["GSE293224_ctrl_uk_vs_thai"] = hedges_g(d.loc[d["batch_uk"] == 1, "chr_gc_score"], d.loc[d["batch_uk"] == 0, "chr_gc_score"])
S["GSE293224_ctrl_n_uk_thai"] = [int((d["batch_uk"] == 1).sum()), int((d["batch_uk"] == 0).sum())]
save_json(S, RES / "causes.json")
