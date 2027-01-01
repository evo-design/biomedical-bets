#!/usr/bin/env python3
"""Step 02: summary tables and every number quoted on the page.

Reads results/per_pert.tsv, sv1_hek293t.tsv, selection.tsv and numbers_01.json (step 01). Writes results/grid.tsv,
results/selection_summary.tsv, results/class_summary.tsv and analysis/orion-expression-floor/numbers.json.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n1 = json.loads((RES / "numbers_01.json").read_text())
pp = pd.read_csv(RES / "per_pert.tsv", sep="\t")
sv = pd.read_csv(RES / "sv1_hek293t.tsv", sep="\t")
sel = pd.read_csv(RES / "selection.tsv", sep="\t")
N = {}

# ------------------------------------------------------------------ threshold grid (one setting changed at a time)
SETTINGS = [("headline", 50, 0.25, 0.01), ("lfc0", 50, 0.0, 0.01), ("lfc0.5", 50, 0.5, 0.01), ("lfc1", 50, 1.0, 0.01),
            ("k20", 20, 0.25, 0.01), ("k100", 100, 0.25, 0.01), ("floor0.001", 50, 0.25, 0.001),
            ("floor0.05", 50, 0.25, 0.05)]
grid = []
for c, d in pp.groupby("context"):
    for name, K, th, fl in SETTINGS:
        hit = d[f"ndeg_lfc{th}"] >= K
        low = d["target_absent"] | (d["target_ctrl_mean"] < fl)
        grid.append({"context": c, "setting": name, "min_degs": K, "abs_log2fc_gt": th, "floor": fl,
                     "hits": int(hit.sum()), "barely_expressed_hits": int((hit & low).sum()),
                     "share": (hit & low).sum() / max(1, hit.sum())})
        N[f"grid_{c}_{name}_hits"] = int(hit.sum())
        N[f"grid_{c}_{name}_ghost"] = int((hit & low).sum())
        N[f"grid_{c}_{name}_share_pct"] = round(100 * (hit & low).sum() / max(1, hit.sum()), 1)
grid = pd.DataFrame(grid)
grid.to_csv(RES / "grid.tsv", sep="\t", index=False, float_format="%.6g")
N["grid_hek293t_min_share_pct"] = round(100 * grid[grid.context == "hek293t"]["share"].min(), 1)

# ------------------------------------------------------------------ composition of the release
cls = []
for c, d in pp.groupby("context"):
    g, e = d[d.barely_expressed], d[~d.barely_expressed]
    N[f"{c}_rows"] = int(len(d))
    N[f"{c}_rows_barely"] = int(len(g))
    N[f"{c}_rows_barely_pct"] = round(100 * len(g) / len(d), 1)
    N[f"{c}_rows_absent"] = int(d.target_absent.sum())
    N[f"{c}_rows_below_floor"] = int((~d.target_absent & (d.target_ctrl_mean < 0.01)).sum())
    N[f"{c}_rows_ctrl_mean_zero"] = int((d.target_ctrl_mean == 0).sum())
    N[f"{c}_hit_rate_barely_pct"] = round(100 * g.hit.mean(), 1)
    N[f"{c}_hit_rate_expressed_pct"] = round(100 * e.hit.mean(), 1)
    tab = [[int(g.hit.sum()), int((~g.hit).sum())], [int(e.hit.sum()), int((~e.hit).sum())]]
    N[f"{c}_hit_rate_fisher_or"] = float(stats.fisher_exact(tab).statistic)
    N[f"{c}_hit_rate_fisher_p"] = float(stats.fisher_exact(tab).pvalue)
    gh, eh = d[d.hit & d.barely_expressed], d[d.hit & ~d.barely_expressed]
    N[f"{c}_ghost_hits"] = int(len(gh))
    N[f"{c}_ghost_hits_absent"] = int(gh.target_absent.sum())
    N[f"{c}_ghost_hits_below_floor"] = int((~gh.target_absent).sum())
    N[f"{c}_ghost_hits_median_degs"] = float(gh["ndeg_lfc0.25"].median())
    N[f"{c}_ghost_hits_max_degs"] = int(gh["ndeg_lfc0.25"].max())
    N[f"{c}_expressed_hits"] = int(len(eh))
    N[f"{c}_expressed_hits_median_degs"] = float(eh["ndeg_lfc0.25"].median())
    N[f"{c}_expressed_hits_max_degs"] = int(eh["ndeg_lfc0.25"].max())
    N[f"{c}_ghost_hits_median_ctrl_mean_present"] = round(float(gh.target_ctrl_mean.median()), 5)
    for name, x in (("ghost_hits", gh), ("expressed_hits", eh), ("barely_rows", g), ("expressed_rows", e)):
        v = x.hpa_hek293_ntpm
        N[f"{c}_{name}_hpa_n"] = int(v.notna().sum())
        N[f"{c}_{name}_hpa_ge1"] = int((v >= 1).sum())
        N[f"{c}_{name}_hpa_median"] = float(v.median())
        N[f"{c}_{name}_nb_any"] = int((x.nb_expressed > 0).sum())
        N[f"{c}_{name}_nb_down"] = int((x.nb_down > 0).sum())
        N[f"{c}_{name}_nb_expected"] = round(float(x.nb_down_expected.sum()), 2)
        cls.append({"context": c, "group": name, "n": len(x), "hpa_with_data": int(v.notna().sum()),
                    "hpa_ntpm_ge1": int((v >= 1).sum()), "hpa_median_ntpm": float(v.median()),
                    "with_expressed_neighbour": int((x.nb_expressed > 0).sum()),
                    "neighbour_down": int((x.nb_down > 0).sum()),
                    "neighbour_down_expected": float(x.nb_down_expected.sum())})
pd.DataFrame(cls).to_csv(RES / "class_summary.tsv", sep="\t", index=False, float_format="%.6g")
N["all_rows"] = int(len(pp))
N["all_rows_barely"] = int(pp.barely_expressed.sum())
N["all_rows_barely_pct"] = round(100 * pp.barely_expressed.mean(), 1)
N["all_ghost_hits"] = int((pp.hit & pp.barely_expressed).sum())
N["all_ghost_hits_pct_rows"] = round(100 * (pp.hit & pp.barely_expressed).mean(), 1)

# ------------------------------------------------------------------ which Orion targets the release keeps
ss = sel.groupby(["context", "class"]).agg(targets=("kept", "size"), kept=("kept", "sum")).reset_index()
ss["kept_pct"] = 100 * ss["kept"] / ss["targets"]
ss.to_csv(RES / "selection_summary.tsv", sep="\t", index=False, float_format="%.6g")
for _, r in ss.iterrows():
    N[f"sel_{r.context}_{r['class']}_targets"] = int(r.targets)
    N[f"sel_{r.context}_{r['class']}_kept"] = int(r.kept)
    N[f"sel_{r.context}_{r['class']}_kept_pct"] = round(float(r.kept_pct), 1)
for c in ("hek293t", "hct116"):
    s = ss[ss.context == c].set_index("class")
    low = s.loc[["absent", "below_floor"]]
    N[f"sel_{c}_barely_kept_pct"] = round(100 * low.kept.sum() / low.targets.sum(), 1)
    N[f"sel_{c}_barely_targets"] = int(low.targets.sum())
    N[f"sel_{c}_ratio_barely_vs_expressed"] = round((low.kept.sum() / low.targets.sum()) /
                                                    (s.loc["expressed", "kept"] / s.loc["expressed", "targets"]), 1)
for k in ("library_targets", "release_unique_perts", "release_perts_in_library", "genes", "rows"):
    N["n1_" + k] = n1[k]

# ------------------------------------------------------------------ the shared axis (SV1) and mitochondrial transcripts
for k in ("sv1_all_var_explained", "sv2_all_var_explained", "sv1_nomt_var_explained"):
    N[k + "_pct"] = round(100 * n1[k], 1)
for k in ("sv1_all_n_abs_cos_ge_0.30", "sv1_all_expressed_hits_n_abs_cos_ge_0.30", "sv1_nomt_n_abs_cos_ge_0.30",
          "sv1_nomt_expressed_hits_n_abs_cos_ge_0.30", "n_mt_genes_in_list", "hpa_hek293_genes"):
    N[k] = n1[k]
N["sv1_all_median_abs_cos_ghost"] = round(n1["sv1_all_median_abs_cos_ghost"], 2)
N["sv1_all_median_abs_cos_expressed"] = round(n1["sv1_all_median_abs_cos_expressed"], 2)
for grp, d in sv.groupby("group"):
    r = stats.pearsonr(d.cos_sv1_nomt, d.mt_mean_lfc)
    N[f"mt_r_{grp}"] = round(float(r.statistic), 2)
    N[f"mt_r_p_{grp}"] = float(r.pvalue)
    N[f"mt_rho_{grp}"] = round(float(stats.spearmanr(d.cos_sv1_nomt, d.mt_mean_lfc).statistic), 2)
    N[f"mt_n_{grp}"] = int(len(d))
    N[f"mt_median_lfc_{grp}"] = round(float(d.mt_mean_lfc.median()), 3)

(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
