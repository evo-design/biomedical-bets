"""Write numbers.json (every number shown on the page) from results/*.tsv.

    python3 analysis/folr1-mouse-alveoli/06_numbers.py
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

# ---------------------------------------------------------------- whole organs
b = rd("bulk_summary.tsv")


def med(sp, organ):
    s = b[(b.species == sp) & (b.organ == organ)].iloc[0]
    return s


bulk = {}
for sp, unit in [("mouse", "CPM"), ("rat", "FPKM"), ("human", "TPM")]:
    lu, ki = med(sp, "lung"), med(sp, "kidney")
    bulk[sp] = {"unit": unit, "lung_median": r(lu["median"], 3), "kidney_median": r(ki["median"], 3),
                "lung_median_1": r(lu["median"], 1), "kidney_median_1": r(ki["median"], 1),
                "n_lung": int(lu.n), "n_kidney": int(ki.n), "lung_max": r(lu["max"], 3), "kidney_min": r(ki["min"], 3),
                "lung_max_2": r(lu["max"], 2), "kidney_min_1": r(ki["min"], 1),
                "disjoint": bool(lu["max"] < ki["min"]),
                "kidney_over_lung": r(ki["median"] / lu["median"], 2), "lung_over_kidney": r(lu["median"] / ki["median"], 5)}
al, ak = med("mouse_allrows", "lung"), med("mouse_allrows", "kidney")
bulk["mouse_allrows"] = {"lung_median": r(al["median"], 3), "kidney_median": r(ak["median"], 2),
                         "kidney_over_lung": r(ak["median"] / al["median"], 0)}
hl, hk = med("human_hpa", "lung"), med("human_hpa", "kidney")
bulk["human_hpa"] = {"lung": r(hl["median"], 1), "kidney": r(hk["median"], 1),
                     "lung_over_kidney": r(hl["median"] / hk["median"], 2)}
s = rd("bulk_samples.tsv")
ms = s[(s.species == "mouse") & (s.organ == "lung")]
bulk["mouse"]["lung_zero_samples"] = int((ms.value == 0).sum())
N["bulk"] = bulk

bg = rd("background_summary.tsv").set_index("set")
N["background"] = {"n_expressed": int(bg.at["expressed_one_to_one", "n"]),
                   "n_human_lung_ge_kidney": int(bg.at["human_lung_ge_kidney", "n"]),
                   "n_mouse_le_1_50": int(bg.at["mouse_ratio_le_1_50", "n"]),
                   "genes_mouse_le_1_50": bg.at["mouse_ratio_le_1_50", "genes"],
                   "n_mouse_le_1_10": int(bg.at["mouse_ratio_le_1_10", "n"]),
                   "folr1_rank": int(bg.at["folr1_mouse_ratio_rank", "n"])}
o = rd("background_orthologs.tsv")
f = o[o.human == "FOLR1"].iloc[0]
N["background"]["folr1_mouse_ratio"] = r(f.m_ratio, 5)
N["background"]["folr1_mouse_kidney_over_lung"] = r(1 / f.m_ratio, 0)
N["background"]["folr1_human_ratio"] = r(f.h_ratio, 2)

# ---------------------------------------------------------------- GSE136831
p = rd("gse136831_pooled.tsv").set_index(["identity", "disease"])
g = {}
for ident, key in [("ATI", "at1"), ("ATII", "at2")]:
    for dz in ["Control", "COPD", "IPF"]:
        x = p.loc[(ident, dz)]
        g[f"{key}_{dz.lower()}"] = {"n_cells": int(x.n_cells), "n_pos": int(x.FOLR1_pos),
                                    "pct_pos": r(100 * x.FOLR1_pos / x.n_cells, 1), "cpm": r(x.FOLR1_cpm, 1),
                                    "n_donors": int(x.n_donors)}
d = rd("gse136831_donors.tsv")
for k in (3, 10, 20):
    q = d[(d.n_at1 >= k) & (d.n_at2 >= k)]
    g[f"donors_min{k}"] = {"n": len(q), "at1_gt_at2": int((q.FOLR1_at1 > q.FOLR1_at2).sum())}
q = d[(d.n_at1 >= 10) & (d.n_at2 >= 10)]
for dz in ["Control", "COPD", "IPF"]:
    qq = q[q.disease == dz]
    g[f"donors_min10_{dz.lower()}"] = {"n": len(qq), "at1_gt_at2": int((qq.FOLR1_at1 > qq.FOLR1_at2).sum())}
g["donor_median_at1"] = r(q.FOLR1_at1.median(), 1)
g["donor_median_at2"] = r(q.FOLR1_at2.median(), 1)
g["donor_min_at2"] = r(q.FOLR1_at2.min(), 1)
g["donor_markers_ok"] = int(((q.AGER_at1 > q.AGER_at2) & (q.SFTPC_at2 > q.SFTPC_at1)).sum())
g["n_donors_total"] = int(d.donor.nunique())
nc = rd("gse136831_numi_check.tsv").iloc[0]
g["numi_match"] = int(nc.total_equals_nUMI)
g["n_cells_total"] = int(nc.cells)
N["gse136831"] = g

# ---------------------------------------------------------------- Census human (other datasets, each donor once)
h = rd("census_human_donors.tsv")
ov = rd("census_atlas_overlap.tsv")
ok = h[h.counted]
rest = h[~h.integrated_atlas & h.markers_ok]
N["census_human"] = {"n_groups": len(h), "n_groups_markers_ok": int(h.markers_ok.sum()),
                     "n_groups_integrated_left_out": int(h.integrated_atlas.sum()),
                     "n_integrated_in_gse136831": int(ov.in_gse136831.sum()),
                     "n_integrated_in_other_dataset": int(ov.in_other_dataset.notna().sum()),
                     "n_groups_same_donor_merged": int(len(rest) - len(ok)),
                     "n_donors": len(ok), "n_reversed": int((ok.FOLR1_at1 <= ok.FOLR1_at2).sum()),
                     "n_reversed_nuclei": int(((ok.FOLR1_at1 <= ok.FOLR1_at2) & (ok.suspension == "nucleus")).sum()),
                     "at1_gt_at2": int((ok.FOLR1_at1 > ok.FOLR1_at2).sum()),
                     "n_collections": int(ok.collection.nunique()), "n_datasets": int(ok.dataset_id.nunique()),
                     "median_at1": r(ok.FOLR1_at1.median(), 1), "median_at2": r(ok.FOLR1_at2.median(), 1),
                     "n_at2_zero": int((ok.FOLR1_at2 == 0).sum()),
                     "median_det_at2_pct": r(100 * ok.FOLR1_det_at2.median(), 1),
                     "median_det_at1_pct": r(100 * ok.FOLR1_det_at1.median(), 1)}

# ---------------------------------------------------------------- mouse
tm = rd("tm_lung_by_type.tsv").set_index(["assay", "cell_type"])
mo = {}
for a in ["FACS", "droplet"]:
    x = tm.loc[(a, "type II pneumocyte")]
    mo[f"tm_{a.lower()}_at2"] = {"n_cells": int(x.n_cells), "folr1_counts": int(x.Folr1), "folr1_pos": int(x.Folr1_pos),
                                 "sftpc_cpm": r(x.Sftpc_cpm, 0)}
x = tm.loc[("droplet", "mesothelial cell")]
mo["tm_droplet_mesothelial"] = {"n_cells": int(x.n_cells), "folr1_pos": int(x.Folr1_pos), "cpm": r(x.Folr1_cpm, 1)}
# Fig. 1F shows these cell types per assay when a group has at least TM_MIN_CELLS cells (same rule in 07_fig1.py)
TM_SHOW_F, TM_MIN_CELLS = ["type II pneumocyte", "endothelial cell", "stromal cell", "mesothelial cell"], 10
tf = tm[tm.index.get_level_values("cell_type").isin(TM_SHOW_F)]
shown = tf[tf.n_cells >= TM_MIN_CELLS]
mo["tm_panel_f"] = {"min_cells": TM_MIN_CELLS, "n_groups_shown": len(shown), "n_groups_dropped": len(tf) - len(shown),
                    "min_cells_shown": int(shown.n_cells.min()), "max_cells_shown": int(shown.n_cells.max()),
                    "dropped": {f"{a}|{c}": int(n) for (a, c), n in tf[tf.n_cells < TM_MIN_CELLS].n_cells.items()}}
cg = rd("census_mouse_groups.tsv")
human_at1 = g["at1_control"]["cpm"]
human_at2 = g["at2_control"]["cpm"]
groups = {}
for _, x in cg.iterrows():
    key = {"Mouse Post-Flu Time Series": "postflu",
           "Developmental single-cell atlas of the murine lung": "lungmap",
           "Whole dataset: Raw counts only": "embryo"}.get(x.dataset)
    if key is None:
        key = "tms_10x" if "10x" in x.dataset else "tms_smartseq2"
    key = f"{key}_{x.disease}_{'adult' if x.adult else 'young'}_{x.type.lower()}"
    exp = (human_at1 if x.type == "AT1" else human_at2) * x.umis / 1e6
    groups[key] = {"n_cells": int(x.n_cells), "n_donors": int(x.n_donors), "umis": int(x.umis),
                   "umis_millions": r(x.umis / 1e6, 2), "folr1_counts": int(x.Folr1), "folr1_pos": int(x.Folr1_pos),
                   "pct_pos": r(100 * x.Folr1_pos / x.n_cells, 1), "cpm": r(x.Folr1_cpm, 2),
                   "expected_at_human_level": r(exp, 0),
                   "ager_cpm": r(x.Ager_cpm, 0), "sftpc_cpm": r(x.Sftpc_cpm, 0)}
mo["census"] = groups
# Tabula Muris Senis includes the 3-month Tabula Muris data; its adult mice beyond 3 months are counted here once
an = rd("census_mouse_animals.tsv")
tms = an[an.dataset.str.contains("ageing tissues in the mouse") & an.stage.str.contains(r"(?:18|20)-month")]
for asy, key in (("10x", "tms_older_10x"), ("Smart-seq2", "tms_older_smartseq2")):
    t = tms[tms.dataset.str.endswith(asy)]
    mo[key] = {"n_mice": int(t.donor.nunique()), "n_at2": int(t.n_at2.sum()), "n_at1": int(t.n_at1.sum()),
               "folr1_counts_at2": int(t.Folr1_counts_at2.sum()), "folr1_pos_at2": int(t.Folr1_pos_at2.sum())}
N["mouse"] = mo
N["human_ref"] = {"at1_control_cpm": human_at1, "at2_control_cpm": human_at2}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
