#!/usr/bin/env python3
"""Positive controls (placenta-restricted retroelement-driven spliced transcripts) and the EGFRvIII negative control.

Depth rule for these presence calls: a run or sample is deep when its total junction coverage (Snaptron metadata) is
at least the median over the normal placental tissue runs. Prevalence = share of deep runs with >= 2 junction reads.
L1-MET (J1) is scored with the same rule so that it can be placed beside the controls (its matched-power analysis is
in 05_power.py). For each junction: prevalence in deep placental tissue runs, in each GTEx tissue with >= 20 deep
samples (highest tissue reported), and in TCGA primary tumours.
Outputs: results/controls_by_set.tsv, results/controls_gtex_tissue.tsv, results/numbers_controls.json."""
import json
import numpy as np
import pandas as pd
from common import BIG, RES, MIN_READS, POS_CONTROLS, wilson

cs = pd.read_csv(BIG / "control_samples.tsv.gz", sep="\t")
ms = pd.read_csv(BIG / "met_samples.tsv.gz", sep="\t")
j1 = ms[["comp", "rail_id", "J1"]].rename(columns={"J1": "reads"}).assign(control="L1-MET (J1)")
cs = pd.concat([cs, j1[["comp", "control", "rail_id", "reads"]]], ignore_index=True)
mt = pd.read_csv(BIG / "meta_tcga.tsv.gz", sep="\t")
mg = pd.read_csv(BIG / "meta_gtex.tsv.gz", sep="\t")
mg = mg[mg.tissue != "Cells - Leukemia cell line (CML)"]
pr = pd.read_csv(RES / "placenta_runs.tsv", sep="\t")
ti = pr[pr.group == "tissue"]
T = float(ti.junction_coverage.median())
names = [p[0] for p in POS_CONTROLS] + ["EGFRvIII", "L1-MET (J1)"]

sets = {
    "placenta tissue": ("srav3h", ti[ti.junction_coverage >= T][["rail_id"]].assign(sub="all")),
    "placenta first trimester": ("srav3h", ti[(ti.junction_coverage >= T) & (ti.trimester == "first")][["rail_id"]]
                                 .assign(sub="all")),
    "placenta term": ("srav3h", ti[(ti.junction_coverage >= T) & (ti.trimester == "term")][["rail_id"]]
                      .assign(sub="all")),
    "GTEx": ("gtexv2", mg[mg.junction_coverage >= T][["rail_id", "tissue"]].rename(columns={"tissue": "sub"})),
    "TCGA tumour": ("tcgav2", mt[(mt.tissue_class == "tumour") & (mt.junction_coverage >= T)][["rail_id", "project"]]
                    .rename(columns={"project": "sub"})),
}
N = {"depth_threshold_junction_coverage": int(T), "placenta_tissue_deep_runs": int((ti.junction_coverage >= T).sum())}
rows, trows = [], []
for setname, (comp, ids) in sets.items():
    for nm in names:
        x = cs[(cs.comp == comp) & (cs.control == nm)][["rail_id", "reads"]]
        d = ids.merge(x, on="rail_id", how="left").fillna({"reads": 0})
        d["pos"] = d.reads >= MIN_READS
        lo, hi = wilson(int(d.pos.sum()), len(d))
        rows.append({"set": setname, "junction": nm, "n": len(d), "pos": int(d.pos.sum()), "prev": d.pos.mean(),
                     "lo": lo, "hi": hi})
        if setname == "GTEx":
            for tis, y in d.groupby("sub"):
                if len(y) >= 20:
                    trows.append({"junction": nm, "tissue": tis, "n": len(y), "pos": int(y.pos.sum()),
                                  "prev": y.pos.mean()})
        if setname == "TCGA tumour" and nm == "EGFRvIII":
            gbm = d[d["sub"] == "GBM"]
            N["egfrviii_gbm"] = {"n": len(gbm), "pos": int(gbm.pos.sum())}
cb = pd.DataFrame(rows)
cb.to_csv(RES / "controls_by_set.tsv", sep="\t", index=False, float_format="%.6g")
ct = pd.DataFrame(trows).sort_values(["junction", "prev"], ascending=[True, False])
ct.to_csv(RES / "controls_gtex_tissue.tsv", sep="\t", index=False, float_format="%.6g")
for nm in names:
    p = cb[(cb.junction == nm)].set_index("set")
    top = ct[ct.junction == nm].sort_values("prev", ascending=False)
    top_ex_testis = top[top.tissue != "Testis"]
    N[nm] = {"placenta_n": int(p.loc["placenta tissue", "n"]), "placenta_pos": int(p.loc["placenta tissue", "pos"]),
             "placenta_prev_pct": round(100 * p.loc["placenta tissue", "prev"], 1),
             "placenta_first_prev_pct": round(100 * p.loc["placenta first trimester", "prev"], 1),
             "placenta_term_prev_pct": round(100 * p.loc["placenta term", "prev"], 1),
             "gtex_prev_pct": round(100 * p.loc["GTEx", "prev"], 2),
             "gtex_top_tissue": top.tissue.iloc[0] if len(top) else "",
             "gtex_top_tissue_prev_pct": round(100 * top.prev.iloc[0], 1) if len(top) else None,
             "gtex_top_non_testis_tissue": top_ex_testis.tissue.iloc[0] if len(top_ex_testis) else "",
             "gtex_top_non_testis_prev_pct": round(100 * top_ex_testis.prev.iloc[0], 1) if len(top_ex_testis) else None,
             "gtex_tissues_ge_50pct": int((top.prev >= 0.5).sum()),
             "tcga_tumour_prev_pct": round(100 * p.loc["TCGA tumour", "prev"], 2)}
pos = [p[0] for p in POS_CONTROLS]
N["n_pos_controls"] = len(pos)
N["n_pos_controls_placenta_ge_50pct"] = int(sum(N[n]["placenta_prev_pct"] >= 50 for n in pos))
N["n_pos_controls_placenta_gt_every_gtex_tissue"] = int(sum(
    N[n]["placenta_prev_pct"] > (N[n]["gtex_top_tissue_prev_pct"] or 0) for n in pos))
N["n_pos_controls_placenta_gt_every_non_testis_tissue"] = int(sum(
    N[n]["placenta_prev_pct"] > (N[n]["gtex_top_non_testis_prev_pct"] or 0) for n in pos))
json.dump(N, open(RES / "numbers_controls.json", "w"), indent=1)
print(cb.pivot(index="junction", columns="set", values="prev").round(3).to_string())
print(json.dumps(N, indent=1))
