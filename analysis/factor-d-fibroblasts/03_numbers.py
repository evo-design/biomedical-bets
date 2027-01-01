"""Summary tables and numbers.json (every number shown on the page) from results/cells_*.tsv and the bulk tables.

    python3 analysis/factor-d-fibroblasts/03_numbers.py

Writes results/atlas_fibroblast_groups.tsv (fibroblast-like groups of at least 50 cells in Tabula Sapiens and Tabula
Muris Senis, with the organ used in Fig. 1A), results/pairs.tsv (same-study and other-study comparisons),
results/pairs_by_donor.tsv (per donor or mouse), results/positive_controls.tsv (the mouse cell type of one tissue with
the highest Cfd detection in each mouse dataset), and numbers.json.
"""
import json

import pandas as pd

from common import AN, MIN_CELLS, RES, is_fib, log

N = {}


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


def frac(n, k):
    return {"n_cells": int(n), "n_cfd": int(k), "fraction": r(k / n), "pct": r(100 * k / n, 1), "pct2": r(100 * k / n, 2)}


# ---------------------------------------------------------------- Tabula Sapiens and Tabula Muris Senis
ORGAN_TS = {"cardiac atrium": "heart", "cardiac ventricle": "heart", "lung": "lung",
            "muscle of abdomen": "skeletal muscle", "muscle of pelvic diaphragm": "skeletal muscle",
            "muscle tissue": "skeletal muscle", "rectus abdominis muscle": "skeletal muscle",
            "skin of abdomen": "skin", "skin of body": "skin", "skin of chest": "skin", "prostate gland": "prostate",
            "trachea": "trachea", "mammary gland": "mammary gland", "bladder organ": "bladder"}
ORGAN_TMS = {"heart": "heart", "lung": "lung", "limb muscle": "skeletal muscle", "diaphragm": "skeletal muscle",
             "trachea": "trachea", "mammary gland": "mammary gland"}
ADIPOSE_TMS = {"adipose tissue", "brown adipose tissue", "gonadal fat pad", "mesenteric fat pad",
               "subcutaneous adipose tissue"}

groups = []
for lab, g, species in (("ts", "CFD", "human"), ("tms10x", "Cfd", "mouse"), ("tmsss2", "Cfd", "mouse")):
    t = rd(f"cells_{lab}.tsv")
    if lab == "ts":
        t = t[t.assay == "10x 3' v3"]
    t = t[t.cell_type.map(is_fib)]
    a = t.groupby(["tissue", "cell_type"]).agg(n_cells=("n_cells", "sum"), n_cfd=(f"n_{g}", "sum"),
                                               n_donors=("donor_id", "nunique")).reset_index()
    a = a[a.n_cells >= MIN_CELLS].copy()
    a["fraction"] = a.n_cfd / a.n_cells
    a.insert(0, "species", species)
    a.insert(0, "atlas", lab)
    omap = ORGAN_TS if lab == "ts" else ORGAN_TMS
    a["organ"] = a.tissue.map(omap)
    if lab != "ts":
        a.loc[a.tissue.isin(ADIPOSE_TMS), "organ"] = "adipose (control)"
    groups.append(a)
G = pd.concat(groups).sort_values(["atlas", "tissue", "cell_type"]).reset_index(drop=True)
G.to_csv(RES / "atlas_fibroblast_groups.tsv", sep="\t", index=False, float_format="%.6g")


def grp_rec(row):
    return frac(row.n_cells, row.n_cfd) | {"n_donors": int(row.n_donors)}


def organ_summary(sub):
    return {"min": r(sub.fraction.min()), "max": r(sub.fraction.max()), "min_pct": r(100 * sub.fraction.min(), 1),
            "max_pct": r(100 * sub.fraction.max(), 1), "min_pct2": r(100 * sub.fraction.min(), 2),
            "max_pct2": r(100 * sub.fraction.max(), 2), "n_groups": int(len(sub)), "n_cells": int(sub.n_cells.sum()),
            "pooled_pct": r(100 * sub.n_cfd.sum() / sub.n_cells.sum(), 1)}


ts = G[G.atlas == "ts"]
tms = G[G.atlas != "ts"]
N["ts"] = {"groups": {f"{t} | {c}": grp_rec(row) for (t, c), row in ts.set_index(["tissue", "cell_type"]).iterrows()},
           "organs": {o: organ_summary(s) for o, s in ts[ts.organ.notna()].groupby("organ")},
           "n_fibroblast_groups": int(len(ts)), "n_tissues": int(ts.tissue.nunique())}
five = ts[ts.organ.isin(["heart", "lung", "skeletal muscle", "skin", "prostate"])]
N["ts"]["five_organs"] = organ_summary(five)
mapped = ts[ts.organ.notna()]
N["ts"]["mapped_organs"] = organ_summary(mapped)
low = ts[ts.fraction < 0.5].sort_values("fraction")
N["ts"]["below_half"] = {"n_groups": int(len(low)), "tissues": sorted(low.tissue.unique().tolist())}
N["tms"] = {
    "groups": {f"{a} | {t} | {c}": grp_rec(row) for (a, t, c), row in tms.set_index(["atlas", "tissue", "cell_type"]).iterrows()},
    "organs": {o: organ_summary(s) for o, s in tms[tms.organ.notna() & (tms.organ != "adipose (control)")].groupby("organ")},
}
mt = tms[tms.organ.notna() & (tms.organ != "adipose (control)")]
N["tms"]["matched_organs"] = organ_summary(mt) | {"n_mice_max": int(mt.n_donors.max())}
nonfat = tms[tms.organ != "adipose (control)"]
N["tms"]["all_nonadipose"] = organ_summary(nonfat)
N["tms"]["n_mice_10x"] = int(rd("cells_tms10x.tsv").donor_id.nunique())
N["tms"]["n_mice_ss2"] = int(rd("cells_tmsss2.tsv").donor_id.nunique())
cts = rd("cells_ts.tsv")
N["ts"]["n_donors"] = int(cts.donor_id.nunique())
cf = cts[(cts.assay == "10x 3' v3") & cts.cell_type.map(is_fib)].copy()
cf["organ"] = cf.tissue.map(ORGAN_TS)
keep = set(zip(ts.tissue, ts.cell_type))
cf = cf[[(a, b) in keep for a, b in zip(cf.tissue, cf.cell_type)]]
for o, s in cf[cf.organ.notna()].groupby("organ"):
    N["ts"]["organs"][o]["n_donors"] = int(s.donor_id.nunique())
N["ts"]["five_organs"]["n_donors"] = int(cf[cf.organ.isin(["heart", "lung", "skeletal muscle", "skin",
                                                          "prostate"])].donor_id.nunique())

# Background: CFD in endothelial cells (not expected to make it) of the same Tabula Sapiens tissues.
ce = cts[(cts.assay == "10x 3' v3") & cts.tissue.isin(ORGAN_TS) & cts.cell_type.str.contains("endothelial")]
ce = ce.groupby("tissue").agg(n_cells=("n_cells", "sum"), n_cfd=("n_CFD", "sum")).reset_index()
ce["fraction"] = ce.n_cfd / ce.n_cells
ce = ce.sort_values("fraction")
N["ts"]["endothelial_background"] = {"n_tissues": int(len(ce)), "min_pct": r(100 * ce.fraction.min(), 1),
                                     "max_pct": r(100 * ce.fraction.max(), 1), "min_tissue": ce.tissue.iloc[0],
                                     "max_tissue": ce.tissue.iloc[-1],
                                     "max_tissue_n_cells": int(ce.n_cells.iloc[-1])}

# ---------------------------------------------------------------- same-study pairs and other mouse datasets
PAIRS = [  # (key, label file, gene, filters)
    ("prostate_human", "hs_prostate", "CFD", {"disease": ["normal"], "cell_type": [
        "fibroblast of connective tissue of glandular part of prostate",
        "fibroblast of connective tissue of nonglandular part of prostate"]}),
    ("prostate_mouse", "mm_prostate", "Cfd", {"cell_type": ["fibroblast", "fibroblast of connective tissue of prostate"]}),
    ("prostate_mouse_gland", "mm_prostate", "Cfd", {"tissue": ["prostate gland"],
                                                    "cell_type": ["fibroblast", "fibroblast of connective tissue of prostate"]}),
    ("prostate_human_endothelial", "hs_prostate", "CFD", {"disease": ["normal"], "cell_type": [
        "prostate gland microvascular endothelial cell"]}),
    ("heart_human_cells", "hs_heart", "CFD", {"suspension_type": ["cell"], "cell_type": ["fibroblast"]}),
    ("heart_human_nuclei", "hs_heart", "CFD", {"suspension_type": ["nucleus"], "cell_type": ["fibroblast"]}),
    ("heart_human_cells_endothelial", "hs_heart", "CFD", {"suspension_type": ["cell"], "cell_type": [
        "capillary endothelial cell", "endothelial cell", "endothelial cell of artery", "vein endothelial cell"]}),
    ("heart_human_nuclei_cardiomyocyte", "hs_heart", "CFD", {"suspension_type": ["nucleus"], "cell_type": [
        "regular atrial cardiac myocyte", "regular ventricular cardiac myocyte"]}),
    ("heart_human_nuclei_pericyte", "hs_heart", "CFD", {"suspension_type": ["nucleus"], "cell_type": ["pericyte"]}),
    ("muscle_human", "hs_muscle", "CFD", {"cell_type": ["fibroblast", "fibroblast of the aortic adventitia"]}),
    ("muscle_mouse", "mm_muscle", "Cfd", {"cell_type": ["fibroblast"]}),
    ("muscle_mouse_cells", "mm_muscle", "Cfd", {"cell_type": ["fibroblast"], "suspension_type": ["cell"]}),
    ("muscle_mouse_nuclei", "mm_muscle", "Cfd", {"cell_type": ["fibroblast"], "suspension_type": ["nucleus"]}),
    ("muscle_mouse_adipocyte", "mm_muscle", "Cfd", {"cell_type": ["adipocyte"]}),
    ("skin_mouse", "mm_skin", "Cfd", {"disease": ["normal"], "cell_type": ["skin fibroblast"]}),
    ("heart_mouse_mi_study", "mm_heart", "Cfd", {"disease": ["normal"], "tissue": ["heart"], "cell_type": ["fibroblast"]}),
    ("heart_mouse_mi_study_infarct", "mm_heart", "Cfd", {"disease": ["myocardial infarction"], "tissue": ["heart"],
                                                          "cell_type": ["fibroblast"]}),
]
prow, drow = [], []
for key, lab, g, filt in PAIRS:
    t = rd(f"cells_{lab}.tsv")
    m = pd.Series(True, index=t.index)
    for c, allowed in filt.items():
        miss = set(allowed) - set(t[c])
        if miss:
            raise SystemExit(f"{key}: values not found in {c}: {miss}")
        m &= t[c].isin(allowed)
    sub = t[m]
    n, k = int(sub.n_cells.sum()), int(sub[f"n_{g}"].sum())
    prow.append(dict(key=key, dataset=sub.dataset.iloc[0], n_cells=n, n_cfd=k, fraction=k / n,
                     n_donors=int(sub.donor_id.nunique())))
    d = sub.groupby("donor_id").agg(n_cells=("n_cells", "sum"), n_cfd=(f"n_{g}", "sum")).reset_index()
    for _, x in d.iterrows():
        drow.append(dict(key=key, donor_id=x.donor_id, n_cells=int(x.n_cells), n_cfd=int(x.n_cfd),
                         fraction=x.n_cfd / x.n_cells))
P = pd.DataFrame(prow)
P.to_csv(RES / "pairs.tsv", sep="\t", index=False, float_format="%.6g")
D = pd.DataFrame(drow).sort_values(["key", "donor_id"])
D.to_csv(RES / "pairs_by_donor.tsv", sep="\t", index=False, float_format="%.6g")
N["pairs"] = {row.key: frac(row.n_cells, row.n_cfd) | {"n_donors": int(row.n_donors)} for row in P.itertuples()}
N["pairs"]["muscle_mouse"]["pct3"] = r(100 * P.set_index("key").at["muscle_mouse", "fraction"], 2)
for key in ("prostate_human", "prostate_mouse", "muscle_human", "muscle_mouse", "heart_human_cells",
            "heart_human_nuclei"):
    d = D[(D.key == key) & (D.n_cells >= 20)]
    N["pairs"][key]["donors_20cells"] = {"n": int(len(d)), "min_pct": r(100 * d.fraction.min(), 1),
                                         "max_pct": r(100 * d.fraction.max(), 1),
                                         "max_pct2": r(100 * d.fraction.max(), 2)}
pp = P.set_index("key")
N["pairs"]["muscle_fold"] = r(pp.at["muscle_human", "fraction"] / pp.at["muscle_mouse", "fraction"], 0)
N["pairs"]["prostate_fold"] = r(pp.at["prostate_human", "fraction"] / pp.at["prostate_mouse", "fraction"], 0)
N["pairs"]["prostate_gland_fold"] = r(pp.at["prostate_human", "fraction"] / pp.at["prostate_mouse_gland", "fraction"], 0)
# The mouse muscle fat cells are almost all nuclei; count both suspension types.
mmm = rd("cells_mm_muscle.tsv")
mad = mmm[mmm.cell_type == "adipocyte"].groupby("suspension_type").n_cells.sum()
assert int(mad.sum()) == N["pairs"]["muscle_mouse_adipocyte"]["n_cells"]
N["pairs"]["muscle_mouse_adipocyte"]["n_nuclei"] = int(mad.get("nucleus", 0))
N["pairs"]["muscle_mouse_adipocyte"]["n_whole_cells"] = int(mad.get("cell", 0))
# Distinct mice: the deposited mouse prostate data pool two mice under one donor label ("musAd004, musAd005").
for key in ("prostate_mouse", "prostate_mouse_gland"):
    ids = {m.strip() for lab in D[D.key == key].donor_id for m in str(lab).split(",")}
    N["pairs"][key]["n_mice"] = int(len(ids))

# Positive control per mouse dataset: the cell type of one tissue (at least 50 cells) with the highest Cfd detection.
pc = []
for lab in ("tms10x", "tmsss2", "mm_prostate", "mm_muscle", "mm_heart", "mm_skin"):
    t = rd(f"cells_{lab}.tsv")
    a = t.groupby(["tissue", "cell_type"]).agg(n_cells=("n_cells", "sum"), n_cfd=("n_Cfd", "sum")).reset_index()
    a = a[a.n_cells >= MIN_CELLS]
    a["fraction"] = a.n_cfd / a.n_cells
    top = a.sort_values(["fraction", "tissue", "cell_type"], ascending=[False, True, True]).iloc[0]
    pc.append(dict(dataset=lab, tissue=top.tissue, cell_type=top.cell_type, n_cells=int(top.n_cells), n_cfd=int(top.n_cfd),
                   fraction=top.fraction, total_cells=int(t.n_cells.sum()), total_cfd=int(t.n_Cfd.sum())))
PC = pd.DataFrame(pc)
PC.to_csv(RES / "positive_controls.tsv", sep="\t", index=False, float_format="%.6g")
N["positive_controls"] = {x.dataset: frac(x.n_cells, x.n_cfd) | {"tissue": x.tissue, "cell_type": x.cell_type,
                                                                  "total_cells": x.total_cells, "total_cfd": x.total_cfd}
                          for x in PC.itertuples()}

# ---------------------------------------------------------------- bulk
b = rd("bulk_cfd_summary.tsv")
N["bulk"] = {f"{o}_{s}": {"median": r(m, 2), "median1": r(m, 1), "median0": r(m, 0), "min": r(lo, 2), "max": r(hi, 2),
                          "max0": r(hi, 0), "n": int(n)}
             for o, s, m, lo, hi, n in zip(b.organ, b.species, b["median"], b["min"], b["max"], b.n)}
bb = b.set_index(["organ", "species"])["median"]
N["bulk"]["heart_human_over_mouse"] = r(bb[("heart", "human")] / bb[("heart", "mouse")], 0)
N["bulk"]["heart_human_over_rat"] = r(bb[("heart", "human")] / bb[("heart", "rat")], 0)
N["bulk"]["heart_macaque_over_mouse"] = r(bb[("heart", "macaque")] / bb[("heart", "mouse")], 0)

(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=False) + "\n")
log("numbers.json written:", len(json.dumps(N)), "characters")
log(P.to_string())
log(PC.to_string())
