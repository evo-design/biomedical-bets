"""numbers.json and the summary tables behind the page, from results/groups_*.tsv and results/raredon_classes.tsv.

    python3 analysis/rodent-lung-net/03_numbers.py
"""
import json

import numpy as np
import pandas as pd

from common import AN, CLASSES, DATASETS, EC_CLASS, LUNG, RES


def pct(a, b, d=2):
    return round(100.0 * a / b, d) if b else None


def lung_ec(label):
    t = pd.read_csv(RES / f"groups_{label}.tsv", sep="\t", keep_default_na=False)
    tis, dev = LUNG[label]
    t = t[t.tissue.isin(tis)]
    if dev:
        t = t[t.dev == dev]
    t = t.assign(cls=t.author_label.map(EC_CLASS[label]))
    return t


N = {"datasets": {}, "hlca": {}, "raredon": {}, "controls": {}}
rows = []
for label, (ds, sp, _, name) in DATASETS.items():
    t = lung_ec(label)
    full = pd.read_csv(RES / f"groups_{label}.tsv", sep="\t", keep_default_na=False)
    states = {"all": t}
    if label == "hlca":
        states = {"normal": t[t.disease == "normal"], "disease": t[t.disease != "normal"]}
    d = {"species": sp, "id": ds, "slc6a2_positive_cells_all_tissues": int(full.pos_SLC6A2.sum()),
         "cells_all_tissues": int(full.n.sum())}
    for st, tt in states.items():
        cls = {}
        ec = tt.dropna(subset=["cls"])
        for c in sorted(ec.cls.unique()):
            g = ec[ec.cls == c]
            n, p2, p4 = int(g.n.sum()), int(g.pos_SLC6A2.sum()), int(g.pos_SLC6A4.sum())
            cls[c] = {"n": n, "slc6a2_pos": p2, "slc6a2_pct": pct(p2, n), "slc6a4_pos": p4, "slc6a4_pct": pct(p4, n, 1),
                      "n_donors_sum": int(g.n_donors.sum())}
            rows.append({"dataset": label, "species": sp, "state": st, "class": c, "n": n, "slc6a2_pos": p2,
                         "slc6a4_pos": p4})
        n_all, p_all = int(ec.n.sum()), int(ec.pos_SLC6A2.sum())
        cls["all endothelial"] = {"n": n_all, "slc6a2_pos": p_all, "slc6a2_pct": pct(p_all, n_all, 3)}
        d[st] = cls
    N["datasets"][label] = d
pd.DataFrame(rows).sort_values(["dataset", "state", "class"]).to_csv(RES / "ec_classes.tsv", sep="\t", index=False)


def ratio(a, b):
    """Share of SLC6A2-positive cells in class a over that in class b, from the unrounded counts."""
    return (a["slc6a2_pos"] / a["n"]) / (b["slc6a2_pos"] / b["n"])


# Mouse vein over capillary, per dataset
for label in ("tms10x", "tmsfacs", "mmlungdev"):
    c = N["datasets"][label]["all"]
    N["datasets"][label]["vein_over_capillary"] = round(ratio(c["vein"], c["capillary"]), 1)

# Share of mouse lung endothelium that is venous, and share of Slc6a2-positive endothelial cells that are venous
for label in ("tms10x", "tmsfacs", "mmlungdev"):
    c = N["datasets"][label]["all"]
    n_ec = sum(c[k]["n"] for k in c if k != "all endothelial" and "n" in c[k])
    pos_ec = sum(c[k]["slc6a2_pos"] for k in c if k != "all endothelial" and "n" in c[k])
    N["datasets"][label]["vein_share_of_ec_pct"] = pct(c["vein"]["n"], n_ec, 1)
    N["datasets"][label]["capillary_aerocyte_share_of_ec_pct"] = pct(c["capillary"]["n"] + c["aerocyte"]["n"], n_ec, 1)
    N["datasets"][label]["vein_share_of_slc6a2_pos_ec_pct"] = pct(c["vein"]["slc6a2_pos"], pos_ec, 1)

# Human pulmonary endothelium pooled over the lung atlases (Travaglini 10x and Smart-seq2 are separate donors' cells
# only in part, so this pool is descriptive)
h = N["datasets"]
pulm = ["artery", "capillary", "aerocyte", "vein", "lymphatic"]
N["controls"]["trav10x_pulmonary_ec"] = {
    "n": sum(h["trav10x"]["all"][c]["n"] for c in pulm),
    "slc6a2_pos": sum(h["trav10x"]["all"][c]["slc6a2_pos"] for c in pulm)}

# HLCA: groups of one tissue, study, disease, cell type, author label, and assay (ages pooled) with at least 50 cells
t = lung_ec("hlca").dropna(subset=["cls"])
t = t.groupby(["tissue", "study", "disease", "cell_type", "author_label", "cls", "assay"], as_index=False)[["n", "pos_SLC6A2"]].sum()
t = t.assign(F=t.pos_SLC6A2 / t.n, state=np.where(t.disease == "normal", "normal", "disease"))
g50 = t[t.n >= 50]
top = g50.sort_values(["F", "n"], ascending=[False, False]).iloc[0]
N["hlca"] = {
    "cells_millions": round(N["datasets"]["hlca"]["cells_all_tissues"] / 1e6, 2),
    "n_studies_all": int(pd.read_csv(RES / "groups_hlca.tsv", sep="\t", keep_default_na=False).study.nunique()),
    "n_studies_ec": int(t.study.nunique()),
    "n_diseases": int(t[t.disease != "normal"].disease.nunique()),
    "n_ec_cells": int(t.n.sum()),
    "n_ec_slc6a2_pos": int(t.pos_SLC6A2.sum()),
    "groups_ge50": int(len(g50)),
    "groups_ge50_F_ge_0.05": int((g50.F >= 0.05).sum()),
    "groups_ge50_F_ge_0.2": int((g50.F >= 0.2).sum()),
    "max_group_pct": round(100 * float(top.F), 1), "max_group_label": str(top.author_label),
    "max_group_n": int(top.n), "max_group_pos": int(top.pos_SLC6A2), "max_group_study": str(top.study),
    "max_group_disease": str(top.disease),
    "vein_groups_ge50": int((g50.cls == "vein").sum()),
    "vein_max_group_pct": round(100 * float(g50[g50.cls == "vein"].F.max()), 1),
    "vein_studies_normal": int(t[(t.cls == "vein") & (t.state == "normal")].study.nunique()),
    "vein_studies_disease": int(t[(t.cls == "vein") & (t.state == "disease")].study.nunique()),
}
g50.sort_values(["cls", "tissue", "study", "disease", "cell_type", "author_label", "assay"])[
    ["tissue", "study", "disease", "state", "cell_type", "author_label", "cls", "assay", "n", "pos_SLC6A2", "F"]].to_csv(
    RES / "hlca_ec_groups.tsv", sep="\t", index=False)

# Positive controls: SLC6A2 is detected in other cells of each human dataset
ts = pd.read_csv(RES / "groups_ts.tsv", sep="\t", keep_default_na=False)
tsg = ts.groupby(["tissue", "cell_type"])[["n", "pos_SLC6A2"]].sum().reset_index()
tsg = tsg[tsg.n >= 100].assign(F=lambda x: x.pos_SLC6A2 / x.n).sort_values("F", ascending=False)
best = tsg.iloc[0]
N["controls"]["ts_top_group"] = {"tissue": best.tissue, "cell_type": best.cell_type, "n": int(best.n),
                                 "pos": int(best.pos_SLC6A2), "pct": round(100 * float(best.F), 1)}
tsg.head(15).to_csv(RES / "ts_slc6a2_top_groups.tsv", sep="\t", index=False)

# Raredon et al. 2019: one laboratory, four species
r = pd.read_csv(RES / "raredon_classes.tsv", sep="\t")
SAMPLE_COLS = {"mouse": ["n_mMouse", "n_fMouse"], "rat": ["n_mRat", "n_fRat"], "pig": ["n_Pig1", "n_Pig2"],
               "human": ["n_Hum1", "n_Hum2"]}
for sp in ["mouse", "rat", "pig", "human"]:
    d = {}
    for _, x in r[r.species == sp].iterrows():
        d[x["class"]] = {"n": int(x.n), "slc6a2_pos": int(x.pos_SLC6A2), "slc6a2_pct": pct(x.pos_SLC6A2, x.n, 1)}
        if not pd.isna(x[SAMPLE_COLS[sp][0]]):  # endothelial classes: cells from each animal or donor
            by = {col[2:]: int(x[col]) for col in SAMPLE_COLS[sp]}
            if sum(by.values()) != int(x.n):
                raise SystemExit(f"{sp} {x['class']}: per-sample counts {by} do not sum to {int(x.n)}")
            d[x["class"]]["n_by_sample"] = by
        if "pos_SLC6A4" in x and not pd.isna(x.pos_SLC6A4):
            d[x["class"]]["slc6a4_pos"] = int(x.pos_SLC6A4)
            d[x["class"]]["slc6a4_pct"] = pct(x.pos_SLC6A4, x.n, 1)
            for m in ("VWF", "NR2F2", "CPE", "ACKR1"):
                if f"pos_{m}" in x and not pd.isna(x[f"pos_{m}"]):
                    d[x["class"]][f"{m.lower()}_pct"] = pct(x[f"pos_{m}"], x.n, 0)
    ec = r[(r.species == sp) & ~r["class"].isin(["all cells", "non-endothelial cells"])]
    d["all endothelial"] = {"n": int(ec.n.sum()), "slc6a2_pos": int(ec.pos_SLC6A2.sum())}
    if d["capillary"]["slc6a2_pos"]:
        d["vein_over_capillary"] = round(ratio(d["vein"], d["capillary"]), 0)
    N["raredon"][sp] = d

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
