"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/f8-heart-endothelium/04_numbers.py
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


def cell(row):
    d = {"n": int(row.n), "n_f8": int(row.n_f8), "fraction": r(row.F_f8), "pct": r(100 * row.F_f8, 1),
         "pct2": r(100 * row.F_f8, 2), "n_donors": int(row.n_donors),
         "median_total": r(row.median_total, 1), "pecam1_pct": r(100 * row.F_pecam1, 1),
         "cdh5_pct": r(100 * row.F_cdh5, 1), "n_nucleus": int(row.n_nucleus), "n_donors_20": int(row.n_donors_20)}
    if row.n_donors_20 > 0:   # range of F8 detection over donors with at least 20 endothelial cells
        d["donor_pct_min"], d["donor_pct_max"] = r(100 * row.donor_F_f8_min, 1), r(100 * row.donor_F_f8_max, 1)
    return d


N = {}
a = rd("ts_tms_endothelium.tsv")
N["ts_tms"] = {f"{s}_{o}": cell(row) for s, o, row in zip(a.species, a.organ, a.itertuples())}
b = rd("independent_endothelium.tsv")
key = {("lung", "human", "lung blood EC"): "lung_human", ("lung", "mouse", "lung blood EC"): "lung_mouse",
       ("lung", "mouse", "lung lymphatic EC"): "lung_mouse_lymphatic",
       ("muscle", "human", "muscle blood EC"): "muscle_human", ("muscle", "mouse", "muscle blood EC"): "muscle_mouse",
       ("mouse_heart", "mouse", "heart blood EC"): "mi_mouse_heart", ("mouse_heart", "mouse", "liver blood EC"): "mi_mouse_liver",
       ("mouse_heart", "mouse", "kidney blood EC"): "mi_mouse_kidney"}
N["independent"] = {}
for row in b.itertuples():
    k = key.get((row.comparison, row.species, row.group))
    if k is None and row.group.startswith("muscle top cell type"):
        k = "muscle_mouse_top_cell_type"
    elif k is None:  # fat depots
        k = "fat_" + row.species + "_" + row.group.replace(" blood EC", "").replace(" ", "_")
    N["independent"][k] = cell(row)
fat = b[b.comparison == "fat"]
N["fat_range"] = {s: {"min_pct": r(100 * g.F_f8.min(), 1), "max_pct": r(100 * g.F_f8.max(), 1), "n_depots": int(len(g))}
                  for s, g in fat.groupby("species")}
N["mouse_max_ec_pct"] = r(100 * max(N["ts_tms"]["mouse_heart"]["fraction"], N["ts_tms"]["mouse_muscle"]["fraction"],
                                    N["independent"]["mi_mouse_heart"]["fraction"],
                                    N["independent"]["muscle_mouse"]["fraction"]), 1)
N["human_min_heart_muscle_pct"] = r(100 * min(N["ts_tms"]["human_heart"]["fraction"],
                                             N["ts_tms"]["human_muscle"]["fraction"],
                                             N["independent"]["muscle_human"]["fraction"]), 0)
N["human_max_heart_muscle_pct"] = r(100 * max(N["ts_tms"]["human_heart"]["fraction"],
                                             N["ts_tms"]["human_muscle"]["fraction"],
                                             N["independent"]["muscle_human"]["fraction"]), 0)
cm = rd("cm2019_heart.tsv").set_index("species")
N["cm2019_heart"] = {s.lower().replace(" ", "_"): {"n": int(cm.at[s, "n"]), "median_rpkm": r(cm.at[s, "median_rpkm"], 3)}
                     for s in cm.index}
N["cm2019_heart"]["human_over_mouse"] = r(cm.at["Human", "median_rpkm"] / cm.at["Mouse", "median_rpkm"], 0)
ec = rd("ectrap.tsv").set_index("tissue")
N["ectrap"] = {t.lower(): {"ectrap": r(ec.at[t, "ECTRAP"], 2), "lysate": r(ec.at[t, "lysate"], 2)} for t in ec.index}
N["ectrap"]["liver_over_heart"] = r(ec.at["Liver", "ECTRAP"] / ec.at["Heart", "ECTRAP"], 0)
# depth and endothelial-marker checks for the mouse heart and muscle endothelium in the two atlases
N["mouse_heart_muscle_min_pecam1_pct"] = r(min(N["ts_tms"]["mouse_heart"]["pecam1_pct"],
                                             N["ts_tms"]["mouse_muscle"]["pecam1_pct"]), 0)
json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
