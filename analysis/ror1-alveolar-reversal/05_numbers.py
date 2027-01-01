"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/ror1-alveolar-reversal/05_numbers.py
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=2):
    return float(round(float(x), k))


N = {}

# ---------------------------------------------------------------- GSE136831
p = rd("gse136831_pooled.tsv").set_index(["identity", "disease"])
g = {}
for ident, key in [("ATI", "at1"), ("ATII", "at2")]:
    for dz in ["Control", "COPD", "IPF"]:
        x = p.loc[(ident, dz)]
        g[f"{key}_{dz.lower()}"] = {"n_cells": int(x.n_cells), "n_pos": int(x.ROR1_pos),
                                    "pct_pos": r(100 * x.ROR1_pos / x.n_cells, 1), "cpm": r(x.ROR1_cpm, 1),
                                    "n_donors": int(x.n_donors)}
g["control_at1_over_at2"] = r(p.loc[("ATI", "Control")].ROR1_cpm / p.loc[("ATII", "Control")].ROR1_cpm, 1)
d = rd("gse136831_donors.tsv")
for k in (3, 10, 20):
    q = d[(d.n_at1 >= k) & (d.n_at2 >= k)]
    g[f"donors_min{k}"] = {"n": len(q), "at1_gt_at2": int((q.ROR1_at1 > q.ROR1_at2).sum())}
q = d[(d.n_at1 >= 10) & (d.n_at2 >= 10)]
for dz in ["Control", "COPD", "IPF"]:
    qq = q[q.disease == dz]
    g[f"donors_min10_{dz.lower()}"] = {"n": len(qq), "at1_gt_at2": int((qq.ROR1_at1 > qq.ROR1_at2).sum())}
g["donor_median_at1"] = r(q.ROR1_at1.median(), 1)
g["donor_median_at2"] = r(q.ROR1_at2.median(), 1)
g["donor_markers_ok"] = int(((q.AGER_at1 > q.AGER_at2) & (q.SFTPC_at2 > q.SFTPC_at1)).sum())
nc = rd("gse136831_numi_check.tsv").iloc[0]
g["numi_match"] = int(nc.total_equals_nUMI)
g["n_cells_total"] = int(nc.cells)
N["gse136831"] = g

# ---------------------------------------------------------------- Census human
h = rd("census_human_donors.tsv")
ov = rd("census_atlas_overlap.tsv")
ok = h[h.counted]                      # each donor once (see 04_tables.py)
rest = h[~h.integrated_atlas & h.markers_ok]
cells = ok[ok.suspension == "cell"]
nuc = ok[ok.suspension == "nucleus"]
N["census_human"] = {"n_groups": len(h), "n_groups_markers_ok": int(h.markers_ok.sum()),
                     "n_groups_integrated_left_out": int(h.integrated_atlas.sum()),
                     "n_integrated_in_gse136831": int(ov.in_gse136831.sum()),
                     "n_integrated_in_other_dataset": int(ov.in_other_dataset.notna().sum()),
                     "n_groups_same_donor_merged": int(len(rest) - len(ok)),
                     "n_donors": len(ok), "n_reversed": int((ok.ROR1_at1 <= ok.ROR1_at2).sum()),
                     "at1_gt_at2": int((ok.ROR1_at1 > ok.ROR1_at2).sum()),
                     "n_datasets": int(ok.dataset_id.nunique()), "n_collections": int(ok.collection.nunique()),
                     "median_at1": r(ok.ROR1_at1.median(), 1), "median_at2": r(ok.ROR1_at2.median(), 1),
                     "cells": {"n": len(cells), "at1_gt_at2": int((cells.ROR1_at1 > cells.ROR1_at2).sum()),
                               "median_at1": r(cells.ROR1_at1.median(), 1),
                               "median_at2": r(cells.ROR1_at2.median(), 1)},
                     "nuclei": {"n": len(nuc), "at1_gt_at2": int((nuc.ROR1_at1 > nuc.ROR1_at2).sum()),
                                "median_at1": r(nuc.ROR1_at1.median(), 1),
                                "median_at2": r(nuc.ROR1_at2.median(), 1)}}

# ---------------------------------------------------------------- Census mouse
KEYS = {"Mouse Post-Flu Time Series": "postflu", "Developmental single-cell atlas of the murine lung": "lungmap",
        "Whole dataset: Raw counts only": "embryo"}
cg = rd("census_mouse_groups.tsv")
mo = {}
for _, x in cg.iterrows():
    key = KEYS.get(x.dataset)
    if key is None:
        key = "tms_10x" if "10x" in x.dataset else "tms_smartseq2"
    key = f"{key}_{x.disease}_{'adult' if x.adult else 'young'}"
    e = {"n_donors": int(x.n_donors)}
    for t in ["at1", "at2"]:
        e[t] = {"n_cells": int(x[f"n_{t}"]), "umis": int(x[f"umis_{t}"]), "umis_millions": r(x[f"umis_{t}"] / 1e6, 2),
                "ror1_counts": int(x[f"Ror1_{t}"]), "ror1_pos": int(x[f"Ror1_pos_{t}"]),
                "pct_pos": r(100 * x[f"Ror1_pos_{t}"] / x[f"n_{t}"], 1) if x[f"n_{t}"] else None,
                "cpm": r(x[f"Ror1_cpm_{t}"]) if x[f"n_{t}"] else None,
                "ager_cpm": r(x[f"Ager_cpm_{t}"], 0) if x[f"n_{t}"] else None,
                "sftpc_cpm": r(x[f"Sftpc_cpm_{t}"], 0) if x[f"n_{t}"] else None}
    if not pd.isna(x.get("expected_at1_if_equal")):
        e["expected_at1_if_equal"] = r(x.expected_at1_if_equal, 1)
        e["expected_at1_if_equal_0"] = r(x.expected_at1_if_equal, 0)
        e["p_two_sided"] = float(f"{x.p_two_sided:.2g}")
    if e["at1"]["cpm"] and e["at2"]["cpm"]:
        e["at2_over_at1"] = r(e["at2"]["cpm"] / e["at1"]["cpm"], 1)
    mo[key] = e
lmap = cg[cg.dataset == "Developmental single-cell atlas of the murine lung"]
mo["lungmap_all_stages"] = {t: {"n_cells": int(lmap[f"n_{t}"].sum()), "ror1_counts": int(lmap[f"Ror1_{t}"].sum()),
                                "cpm": r(lmap[f"Ror1_{t}"].sum() / lmap[f"umis_{t}"].sum() * 1e6)}
                            for t in ["at1", "at2"]}
for key in ["postflu_normal_adult", "postflu_influenza_adult", "lungmap_normal_adult"]:
    e = mo[key]
    e["expected_at1_at_at2_cpm"] = r(e["at2"]["cpm"] * e["at1"]["umis"] / 1e6, 0)
N["census_mouse"] = mo
an = rd("census_mouse_animals.tsv")
# the uninjured adult post-flu group, mouse by mouse (the pooled binomial test treats counts as independent)
pf = an[(an.dataset == "Mouse Post-Flu Time Series") & (an.disease == "normal") & an.adult]
if len(pf) != mo["postflu_normal_adult"]["n_donors"]:
    raise SystemExit(f"post-flu uninjured adult mice: {len(pf)} with 10 cells of each type, "
                     f"{mo['postflu_normal_adult']['n_donors']} in the pooled group")
mo["postflu_normal_adult"]["per_mouse"] = {"n": len(pf), "at1_counts_max": int(pf.Ror1_counts_at1.max()),
                                           "at2_counts_min": int(pf.Ror1_counts_at2.min()),
                                           "at2_counts_max": int(pf.Ror1_counts_at2.max())}
N["census_mouse_animals"] = {"n": len(an), "at1_gt_at2": int((an.Ror1_at1 > an.Ror1_at2).sum()),
                             "at2_gt_at1": int((an.Ror1_at2 > an.Ror1_at1).sum()),
                             "ties": int((an.Ror1_at2 == an.Ror1_at1).sum()),
                             "markers_ok": int(((an.Ager_at1 > an.Ager_at2) & (an.Sftpc_at2 > an.Sftpc_at1)).sum())}
for ds, key in KEYS.items():
    a = an[an.dataset == ds]
    N["census_mouse_animals"][key] = {"n": len(a), "at1_gt_at2": int((a.Ror1_at1 > a.Ror1_at2).sum()),
                                      "n_donors": int(a.donor.nunique())}

# ---------------------------------------------------------------- GSE148487 sorted cells
s = rd("gse148487_sorted.tsv")
so = {}
for stage, x in s.groupby("stage"):
    hp, sf = x[x["sort"] == "Hopx"], x[x["sort"] == "Sftpc"]
    so[stage] = {"hopx_ror1": [r(v) for v in hp.sort_values("replicate").Ror1],
                 "sftpc_ror1": [r(v) for v in sf.sort_values("replicate").Ror1],
                 "hopx_sftpc": [r(v, 1) for v in hp.sort_values("replicate").Sftpc],
                 "sftpc_sftpc": [r(v, 1) for v in sf.sort_values("replicate").Sftpc],
                 "hopx_ptprc": [r(v, 1) for v in hp.sort_values("replicate").Ptprc],
                 "sftpc_ptprc": [r(v, 1) for v in sf.sort_values("replicate").Ptprc]}
N["gse148487"] = so

# ---------------------------------------------------------------- background
b = rd("background.tsv")
ref = rd("background_mouse_reference.tsv").set_index("set")
bgs = {}
for floor, x in b.groupby("floor"):
    x = x.set_index("set")
    genes = x.at["mouse_at2_ge_2fold_both", "genes"]
    genes = [] if pd.isna(genes) else genes.split(",")
    bgs[f"floor_{floor}"] = {"n_expressed": int(x.at["expressed_one_to_one", "n"]),
                             "n_human_at1_2fold": int(x.at["human_at1_ge_2fold", "n"]),
                             "n_reversed_both": int(x.at["mouse_at2_ge_2fold_both", "n"]),
                             "pct_reversed": r(100 * x.at["mouse_at2_ge_2fold_both", "n"]
                                               / x.at["human_at1_ge_2fold", "n"], 1),
                             "ror1_reversed": "ROR1" in genes,
                             "ror1_rank_by_human_ratio": genes.index("ROR1") + 1 if "ROR1" in genes else None}
bgs["mouse_reference"] = {k: {"cells": int(v.cells), "umis_millions": r(v.umis / 1e6, 2)} for k, v in ref.iterrows()}
bg = rd("background_genes.tsv")
x = bg[bg.human == "ROR1"].iloc[0]
bgs["ror1"] = {k: r(x[k], 2) for k in ["h_at1", "h_at2", "m_postflu_at1", "m_postflu_at2", "m_lungmap_at1",
                                        "m_lungmap_at2", "h_log2", "m_postflu_log2", "m_lungmap_log2"]}
N["background"] = bgs

json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
