"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/btnl9-cultured-brain-endothelium/04_numbers.py
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


N = {}

# ---------------------------------------------------------------- proteome
ps = rd("proteome_summary.tsv").set_index("gene")
smp = rd("proteome_samples.tsv")
N["proteome"] = {}
for g in ps.index:
    x = ps.loc[g]
    v = smp[(smp.gene == g) & (smp.group == "hBMV")].ppm
    N["proteome"][g] = {"bmv_detected": int(x.bmv_detected), "bmv_n": 3, "bmv_median_ppm": r(x.bmv_median, 2),
                        "bmv_values_ppm": [r(t, 2) for t in sorted(v, reverse=True)],
                        "brain_culture_detected": int(x.brain_culture_detected),
                        "n_brain_culture": int(x.n_brain_culture), "culture_detected": int(x.culture_detected),
                        "n_culture": int(x.n_culture), "whole_brain_detected": int(x.brain_detected),
                        "mouse_bmv_detected": int(x.mouse_bmv_detected), "mouse_bmv_n": 3,
                        "monkey_bmv_detected": int(x.monkey_bmv_detected), "monkey_bmv_n": 5}
bg = rd("proteome_background.tsv").iloc[0]
N["proteome"]["background"] = {"n_bmv_3of3": int(bg.n_bmv_3of3), "n_lost_0of12": int(bg.n_lost_0of12),
                               "pct_lost": r(100 * bg.frac_lost, 1),
                               "btnl9_rank_by_bmv_median": int(bg.btnl9_rank_by_bmv_median)}
pp = rd("proteome_panels.tsv")
N["proteome"]["panels"] = {}
for name, df in pp.groupby("panel", sort=False):
    d = df[df.in_table & (df.bmv_detected >= 2)]
    N["proteome"]["panels"][name] = {"n_in_vessels": len(d), "n_lost": int(d.lost.astype(bool).sum()),
                                     "lost": d[d.lost.astype(bool)].gene.tolist()}

# ---------------------------------------------------------------- laser-captured microvessel RNA
lcm = rd("lcm_tpm.tsv")
hv = lcm[(lcm.species == "human") & (lcm.tissue == "microvessel")].tpm
hb = lcm[(lcm.species == "human") & (lcm.tissue == "whole brain")].tpm
mv = lcm[(lcm.species == "mouse") & (lcm.tissue == "microvessel")].tpm
N["lcm"] = {"human_vessel_tpm": [r(t, 2) for t in sorted(hv)], "human_vessel_median": r(hv.median(), 2),
            "human_brain_min": r(hb.min(), 1), "human_brain_max": r(hb.max(), 1),
            "mouse_vessel_max": r(mv.max(), 2), "mouse_vessel_detected": int((mv > 0).sum()), "mouse_vessel_n": len(mv)}

# ---------------------------------------------------------------- fresh versus cultured brain endothelial RNA
fs = rd("fresh_vs_cultured_summary.tsv").iloc[0]
N["fresh_cultured"] = {"btnl9_fresh_47y": r(fs.btnl9_fresh_47y, 1), "btnl9_fresh_13y": r(fs.btnl9_fresh_13y, 1),
                       "btnl9_fresh_mean": r(fs.btnl9_fresh_mean, 1), "btnl9_hbmec": r(fs.btnl9_hbmec, 2),
                       "btnl9_d_bmec1": r(fs.btnl9_d_bmec1, 2), "btnl9_um_bmec": r(fs.btnl9_um_bmec, 2),
                       "btnl9_log2_change": r(fs.btnl9_lfc, 2), "btnl9_fold_drop": r(fs.btnl9_fold_drop, 0),
                       "btnl9_pct_below": r(100 * fs.btnl9_pct_below, 1),
                       "btnl9_cortex_min": r(fs.btnl9_cortex_min, 1), "btnl9_cortex_max": r(fs.btnl9_cortex_max, 1),
                       "n_fresh_donors": int(fs.n_fresh_donors), "fresh_donor_ages": [int(fs.fresh_age_1),
                                                                                    int(fs.fresh_age_2)],
                       "n_stem_cell_samples": int(fs.n_stem_cell_samples), "lost_fold": int(fs.lost_fold), "min_fresh_fpkm": r(fs.min_fresh_fpkm, 0), "n_expressed": int(fs.n_expressed),
                       "n_lost": int(fs.n_lost), "pct_lost": r(100 * fs.frac_lost, 1)}
fe = rd("fresh_vs_cultured_expressed.tsv").set_index("gene")
# scale check: the two tables are not normalized to each other; median log2 change over the expressed genes
N["fresh_cultured"]["median_log2_change"] = r(fe.lfc.median(), 2)
# the stem-cell-derived samples carry little of the general endothelial gene PECAM1
N["fresh_cultured"]["pecam1_fresh"] = r(fe.at["PECAM1", "fresh"], 1)
N["fresh_cultured"]["pecam1_hbmec"] = r(fe.at["PECAM1", "HBMEC"], 0)
N["fresh_cultured"]["pecam1_d_bmec1"] = r(fe.at["PECAM1", "D_BMEC1"], 2)
N["fresh_cultured"]["pecam1_um_bmec"] = r(fe.at["PECAM1", "UM_BMEC"], 2)
fp = rd("fresh_vs_cultured_panels.tsv")
N["fresh_cultured"]["panels"] = {}
for name, df in fp.groupby("panel", sort=False):
    d = df[df.in_table & (df.expressed == True)]  # noqa: E712
    N["fresh_cultured"]["panels"][name] = {"n_expressed": len(d), "n_lost": int((d.lost == True).sum()),  # noqa: E712
                                           "lost": d[d.lost == True].gene.tolist()}  # noqa: E712

# ---------------------------------------------------------------- sorted endothelial cells, human and mouse
se = rd("sorted_ec_summary.tsv").set_index("gene")
x = se.loc["BTNL9"]
wd = rd("walchli_donor_cpm.tsv")
N["sorted_ec"] = {"n_human_libraries": int(wd[wd.gene == "BTNL9"].n_libraries.sum()), "n_exclusion_markers": int(x.n_exclusion_markers),
                  "human_median_cpm": r(x.human_median, 1), "human_min_cpm": r(x.human_min, 1),
                  "human_max_cpm": r(x.human_max, 1), "human_detected": int(x.human_detected),
                  "n_donors": int(x.n_donors), "human_median_pct_cells": r(x.human_median_pct_cells, 1),
                  "human_ec_cells": int(x.human_ec_cells), "mouse_cpm": r(x.mouse_cpm, 2),
                  "mouse_pct_cells": r(x.mouse_pct_cells, 2), "mouse_ec_cells": int(x.mouse_ec_cells)}

out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=1) + "\n")
print(json.dumps(N, indent=1))
