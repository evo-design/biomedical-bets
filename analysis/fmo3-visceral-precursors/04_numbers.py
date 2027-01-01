"""Collect every number shown on the page into numbers.json (values computed from results/)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"
GROUPS = {"mural": ["pericyte", "smooth muscle cell", "mural cell"], "mesothelial": ["mesothelial cell"],
          "endothelial": ["endothelial cell", "endothelial cell of lymphatic vessel"]}


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, (np.floating, float)):
        x = float(x)
        return int(x) if x.is_integer() and abs(x) < 1e15 else float(f"{x:.8g}")
    return x


out = {}
T = pd.read_csv(R / "sign_tests.tsv", sep="\t")
out["sign_tests"] = {s: {r.denominator: {k: getattr(r, k) for k in
                                          ["pairs", "donors_in_depot", "precursor_higher", "adipocyte_higher", "ties",
                                           "p", "pooled_precursor", "pooled_adipocyte", "pooled_ratio",
                                           "umi_ratio_adipocyte_over_precursor", "fmo3_counts_precursor",
                                           "fmo3_counts_adipocyte", "nuclei_precursor", "nuclei_adipocyte"]}
                         for r in g.itertuples()} for s, g in T.groupby("set", sort=False)}
vis = T[T.set.isin(["emont_omental", "laz_visceral"])]
out["visceral_combined"] = {den: {"precursor_higher": int(g.precursor_higher.sum()), "pairs": int(g.pairs.sum())}
                            for den, g in vis.groupby("denominator")}
out["umi_ratio_min"] = T.umi_ratio_adipocyte_over_precursor.min()
out["umi_ratio_max"] = T.umi_ratio_adipocyte_over_precursor.max()
C = pd.read_csv(R / "celltypes.tsv", sep="\t")
out["celltypes"] = {}
for s, g in C.groupby("set", sort=False):
    g = g.set_index("cell_type")
    d = {"nuclei": int(g.nuclei.sum()), "donors": int(g.donors.max()), "FMO3_counts": int(g.FMO3_counts.sum())}
    for role in ["precursor", "adipocyte"]:
        r = g[g.role == role].iloc[0]
        d[role] = {k: r[k] for k in ["nuclei", "FMO3_counts", "FMO3_pos", "FMO3_cpm", "FMO3_per_nucleus", "FMO3_share",
                                     "umis_per_nucleus", "ADIPOQ_cpm", "PLIN1_cpm", "PDGFRA_cpm", "DCN_cpm"]}
        d[role]["FMO3_share_pct"] = 100 * r["FMO3_share"]
        d[role]["frac_pos_pct"] = 100 * r["FMO3_pos"] / r["nuclei"]
    for grp, members in GROUPS.items():
        m = g.loc[g.index.isin(members)]
        if len(m):
            d[grp] = {"FMO3_cpm": m.FMO3_counts.sum() / m.total.sum() * 1e6,
                      "FMO3_share_pct": 100 * m.FMO3_counts.sum() / g.FMO3_counts.sum()}
    out["celltypes"][s] = d
P = pd.read_csv(R / "donor_pairs.tsv", sep="\t")
out["min_nuclei_included"] = int(P.loc[P.included, ["n_p", "n_a"]].min().min())
G = pd.read_csv(R / "gtex_depot.tsv", sep="\t").set_index("model")
out["gtex"] = {m: {k: r[k] for k in ["n", "slope", "lo", "hi", "p"]} for m, r in G.iterrows()}
S = pd.read_csv(R / "gtex_depot_summary.tsv", sep="\t", index_col=0)["value"]
out["gtex_summary"] = {k: S[k] for k in S.index}
out["gtex_summary"]["pct_subcutaneous_higher"] = 100 * S["frac_subcutaneous_higher"]
Fl = pd.read_csv(R / "files.tsv", sep="\t").set_index("file")
out["files"] = {f: {"rows": r.rows, "donors": r.donors} for f, r in Fl.iterrows()}
json.dump(clean(out), open(A / "numbers.json", "w"), indent=1)
print("wrote numbers.json")
