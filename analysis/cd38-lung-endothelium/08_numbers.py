"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/cd38-lung-endothelium/08_numbers.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=2):
    return float(round(float(x), k))


def cell(row):
    out = {"n_cells": int(row.n_cells), "cpm": r(row.cpm), "cpm_1": r(row.cpm, 1), "pos": int(row[[c for c in row.index
           if c.endswith("_pos")][0]]),
           "pct_pos": r(100 * row[[c for c in row.index if c.endswith("_pos")][0]] / row.n_cells, 1)}
    gene_col = [c for c in row.index if c.upper() == "CD38"]
    if gene_col:
        out["umi"] = int(row[gene_col[0]])  # summed raw counts (UMIs in droplet data, reads in Smart-seq2)
    if "n_donors" in row.index and not pd.isna(row.n_donors):
        out["n_donors"] = int(row.n_donors)
    return out


N = {}
hp = rd("human_pooled.tsv")
hu = {}
for _, x in hp.iterrows():
    key = f"{x.study}|{x.group}|{x.condition}"
    hu[key] = cell(x)
N["human"] = hu

hd = rd("human_donors.tsv")
dn = {}
for (study, cond), s in hd.groupby(["study", "condition"]):
    a = s[(s.group == "ATII") & (s.n_cells >= 10)]
    v = s[(s.group == "VE_all") & (s.n_cells >= 10)]
    both = a.merge(v, on="donor", suffixes=("_at2", "_ve"))
    dn[f"{study}|{cond}"] = {"n_donors_at2": len(a), "median_at2": r(a.cpm.median()),
                             "n_donors_ve": len(v), "median_ve": r(v.cpm.median()),
                             "n_donors_both": len(both), "at2_gt_ve": int((both.cpm_at2 > both.cpm_ve).sum())}
N["human_donors"] = dn

mp = rd("mouse_pooled.tsv")
mo = {}
for _, x in mp.iterrows():
    mo[f"{x.study}|{x.group}|{x.condition}"] = cell(x)
N["mouse"] = mo
ah = mp[(mp.study == "Strunz HighResolution") & (mp.group == "activated AT2") & (mp.condition.str.startswith("d"))]
ah = ah[ah.n_cells >= 100]
N["mouse_activated_at2_days"] = {"min_cpm": r(ah.cpm.min(), 1), "max_cpm": r(ah.cpm.max(), 1),
                                 "n_days": len(ah), "min_cells": int(ah.n_cells.min()),
                                 "min_umi": int(ah.Cd38.min()), "max_umi": int(ah.Cd38.max()),
                                 "umi_at_max_cpm": int(ah.loc[ah.cpm.idxmax(), "Cd38"]),
                                 "cells_at_max_cpm": int(ah.loc[ah.cpm.idxmax(), "n_cells"])}

bc = mp[(mp.group == "B cells") & mp.condition.isin(["adult", "PBS", "3m"])]
N["mouse_b_cells_untreated"] = {"min_cpm": r(bc.cpm.min(), 1), "max_cpm": r(bc.cpm.max(), 1), "n_sets": len(bc)}
bg = rd("background.tsv").set_index("setting")
N["background"] = {"n_orthologs": int(bg.at["orthologs_with_values", "n"]),
                   "n_human_at2_ge_50": int(bg.at["human_at2_ge_50", "n"]),
                   "n_at2_gap": int(bg.at["at2_gap", "n"]),
                   "pct_at2_gap": r(100 * bg.at["at2_gap", "n"] / bg.at["human_at2_ge_50", "n"], 1)}
for s in bg.index:
    if s.startswith("reciprocal"):
        N["background"][s] = {"n": int(bg.at[s, "n"]), "genes": bg.at[s, "genes"]}
g = rd("background_genes.tsv")
c = g[g.human == "CD38"].iloc[0]
N["background"]["cd38"] = {k: r(c[k], 2) for k in ["h_at2", "h_ve", "m_FACS_at2", "m_droplet_at2", "m_FACS_endo",
                                                     "m_droplet_endo"]}
ck = rd("gse136831_numi_check.tsv").iloc[0]
N["checks"] = {"gse136831_cells": int(ck.cells), "gse136831_total_equals_nUMI": int(ck.total_equals_nUMI)}
ck2 = rd("gse135893_check.tsv")
N["checks"]["gse135893"] = ck2.iloc[0].to_dict()
N["checks"]["gse135893"] = {k: (int(v) if isinstance(v, (int, np.integer)) else v)
                            for k, v in N["checks"]["gse135893"].items()}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, default=float)
print(json.dumps(N, indent=1, default=float))
