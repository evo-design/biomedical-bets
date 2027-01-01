"""Summary tables and numbers.json (every number shown on the page) from the results/*.tsv tables of steps 01-03.

    python3 analysis/ccl24-human-macrophages/04_numbers.py

Writes results/fig_groups.tsv (the pooled groups drawn in Fig. 1A-B and D), results/fig_donors.tsv (the same groups per
donor, mouse, or sample), and numbers.json.
"""
import json

import pandas as pd

from common import AN, MIN_CELLS, RES, log

N = {}
groups, donors = [], []


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


def frac(n, k):
    return {"n_cells": int(n), "n_ccl24": int(k), "fraction": r(k / n), "pct": r(100 * k / n, 1),
            "pct2": r(100 * k / n, 2)}


def add(key, panel, species, study, label, sub, gene, donor_col=None, extra=None):
    """Pool the rows of `sub` into one group; keep per-donor shares for donors with at least 20 cells."""
    n, k = int(sub.n_cells.sum()), int(sub[f"n_{gene}"].sum())
    if n < MIN_CELLS:
        raise SystemExit(f"{key}: only {n} cells")
    rec = frac(n, k)
    if donor_col is not None:
        d = sub.groupby(donor_col).agg(n_cells=("n_cells", "sum"), n_pos=(f"n_{gene}", "sum")).reset_index()
        rec["n_donors"] = int(len(d))
        if species == "mouse":   # pooled-pair labels such as "3_10_M/3_11_M" hold mice that also appear alone
            rec["n_donors"] = len({m for x in d[donor_col].astype(str) for m in x.split("/")})
        for x in d.itertuples():
            if x.n_cells >= 20:
                donors.append({"key": key, "donor": str(getattr(x, donor_col)), "n_cells": int(x.n_cells),
                               "n_ccl24": int(x.n_pos), "fraction": x.n_pos / x.n_cells})
        dd = d[d.n_cells >= 20]
        rec["n_donors_min20"] = int(len(dd))
        rec["top_donor_n_cells"] = int(d.n_cells.max())
        if len(dd):
            rec["donor_min_pct"] = r(100 * (dd.n_pos / dd.n_cells).min(), 1)
            rec["donor_max_pct"] = r(100 * (dd.n_pos / dd.n_cells).max(), 1)
    if extra:
        rec |= extra
    N[key] = rec
    groups.append({"key": key, "panel": panel, "species": species, "study": study, "label": label} | rec)
    return rec


def marker_share(sub, genes):
    return {f"pct_{g}": r(100 * sub[f"n_{g}"].sum() / sub.n_cells.sum(), 1) for g in genes
            if (sub[f"n_{g}"] >= 0).all()}


# ---------------------------------------------------------------- liver
# both liver studies hold whole cells and nuclei; the two are reported separately, as for the heart below
g = rd("cells_hs_liver_guilliams.tsv")
gm = g[g.cell_type == "macrophage"]
N["hs_guilliams_macrophage"] = frac(gm.n_cells.sum(), gm.n_CCL24.sum()) | {"n_donors": int(gm.donor_id.nunique())}
for st, lab in (("cell", "Macrophages, whole cells"), ("nucleus", "Macrophages, nuclei")):
    s = gm[gm.suspension_type == st]
    add(f"hs_guilliams_macrophage_{st}", "A", "human", "Guilliams 2022", lab, s, "CCL24", "donor_id",
        marker_share(s, ["CD68", "C1QA", "CD5L", "VSIG4"]))
N["hs_guilliams_monocyte"] = frac(g[g.cell_type == "monocyte"].n_cells.sum(), g[g.cell_type == "monocyte"].n_CCL24.sum())
a = rd("cells_hs_liver_andrews.tsv")
ak = a[a.cell_type == "Kupffer cell"]
N["hs_andrews_kupffer"] = frac(ak.n_cells.sum(), ak.n_CCL24.sum()) | {"n_donors": int(ak.donor_id.nunique())}
for st, lab in (("cell", "Kupffer cells, whole cells"), ("nucleus", "Kupffer cells, nuclei")):
    s = ak[ak.suspension_type == st]
    add(f"hs_andrews_kupffer_{st}", "A", "human", "Andrews 2022", lab, s, "CCL24", "donor_id",
        marker_share(s, ["CD68", "CD5L"]))
N["hs_andrews_inflammatory_macrophage"] = frac(a[a.cell_type == "inflammatory macrophage"].n_cells.sum(),
                                               a[a.cell_type == "inflammatory macrophage"].n_CCL24.sum())

rh = rd("ramach_human_samples.tsv")
rh["donor"] = rh["sample"].str.split("_").str[0]
rh["condition"] = rh["donor"].str.rstrip("0123456789")
rh = rh.rename(columns={"n_ccl24": "n_CCL24"})
for cond, lab in (("healthy", "Kupffer-like, healthy"), ("cirrhotic", "Kupffer-like, cirrhotic")):
    s = rh[(rh["class"] == "Kupffer-like macrophage") & (rh.condition == cond)]
    add(f"hs_ramach_kupffer_{cond}", "A", "human", "Ramachandran 2019", lab, s, "CCL24", "donor")
kc = rh[rh["class"] == "Kupffer-like macrophage"]
N["hs_ramach_kupffer_all"] = frac(kc.n_cells.sum(), kc.n_CCL24.sum())
for cls in ("macrophage", "monocyte"):
    s = rh[rh["class"] == cls]
    N[f"hs_ramach_{cls}_all"] = frac(s.n_cells.sum(), s.n_CCL24.sum())
hcl = rd("ramach_human_clusters.tsv")
N["hs_ramach_kupffer_cd5l_pct"] = r(100 * (hcl[hcl["class"] == "Kupffer-like macrophage"].eval("F_CD5L * n_cells").sum()
                                           / hcl[hcl["class"] == "Kupffer-like macrophage"].n_cells.sum()), 1)

ts = rd("cells_ts.tsv")
ts3 = ts[ts.assay == "10x 3' v3"]
s = ts3[(ts3.tissue == "liver") & (ts3.cell_type == "macrophage")]
add("hs_ts_liver_macrophage", "A", "human", "Tabula Sapiens", "Liver macrophages", s, "CCL24", "donor_id")

rm = rd("ramach_mouse_samples.tsv").rename(columns={"n_ccl24": "n_Ccl24"})
rm["condition"] = rm["sample"].str.split("_").str[1]
for cond, lab in (("healthy", "Kupffer-like, healthy"), ("fibrotic", "Kupffer-like, fibrotic")):
    s = rm[(rm["class"] == "Kupffer-like macrophage") & (rm.condition == cond)]
    add(f"mm_ramach_kupffer_{cond}", "A", "mouse", "Ramachandran 2019", lab, s, "Ccl24")
kc = rm[rm["class"] == "Kupffer-like macrophage"]
N["mm_ramach_kupffer_all"] = frac(kc.n_cells.sum(), kc.n_Ccl24.sum())
oth = rm[(rm["class"] != "Kupffer-like macrophage") & (rm.n_cells >= MIN_CELLS)]
of = oth.n_Ccl24 / oth.n_cells
N["mm_ramach_other_classes"] = {"min_pct": r(100 * of.min(), 1), "max_pct": r(100 * of.max(), 1), "n_groups": len(oth),
                                "pooled": frac(oth.n_cells.sum(), oth.n_Ccl24.sum())}
mcl = rd("ramach_mouse_clusters.tsv")
N["mm_ramach_kupffer_clec4f_pct"] = r(100 * (mcl[mcl["class"] == "Kupffer-like macrophage"].eval("F_Clec4f * n_cells")
                                             .sum() / mcl[mcl["class"] == "Kupffer-like macrophage"].n_cells.sum()), 1)
N["ramach_ratio_mouse_over_human_kupffer"] = r(N["mm_ramach_kupffer_all"]["fraction"]
                                               / N["hs_ramach_kupffer_all"]["fraction"], 0)

for lab, study in (("tms10x", "Tabula Muris Senis, droplet"), ("tmsss2", "Tabula Muris Senis, plate")):
    t = rd(f"cells_mm_liver_{lab}.tsv")
    s = t[t.cell_type == "Kupffer cell"]
    add(f"mm_{lab}_kupffer", "A", "mouse", study, "Kupffer cells", s, "Ccl24", "donor_id",
        marker_share(s, ["Clec4f", "Vsig4", "Timd4"]))
    bg = t[t.cell_type.isin(["hepatocyte", "endothelial cell of hepatic sinusoid"])]
    N[f"mm_{lab}_liver_hep_endo"] = frac(bg.n_cells.sum(), bg.n_Ccl24.sum())

# ---------------------------------------------------------------- heart
h = rd("cells_hs_heart.tsv")
for st, lab in (("cell", "Macrophages, whole cells"), ("nucleus", "Macrophages, nuclei")):
    s = h[(h.cell_type == "macrophage") & (h.suspension_type == st)]
    add(f"hs_heart_macrophage_{st}", "B", "human", "Litviňuková 2020", lab, s, "CCL24", "donor_id",
        marker_share(s, ["CD68", "C1QA", "LYVE1"]))
s = h[h.cell_type.str.contains("monocyte")]
N["hs_heart_monocyte_all"] = frac(s.n_cells.sum(), s.n_CCL24.sum())

rc = rd("cells_hs_heart_cardiomyopathy.tsv")
rc = rc[rc.is_primary_data.astype(str) == "True"]
mp = rc[rc.cell_states.str.startswith("MP_")]
DIS = {"normal": "Macrophages, normal", "dilated cardiomyopathy": "Macrophages, dilated",
       "arrhythmogenic right ventricular cardiomyopathy": "Macrophages, arrhythmogenic"}
for dis, lab in DIS.items():
    key = "hs_reichart_macrophage_" + dis.split()[0]
    add(key, "B", "human", "Reichart 2022", lab, mp[mp.disease == dis], "CCL24", "donor_id")
gs = mp.groupby(["cell_states", "disease"]).agg(n_cells=("n_cells", "sum"), n=("n_CCL24", "sum")).reset_index()
gs = gs[gs.n_cells >= MIN_CELLS]
top = gs.loc[(gs.n / gs.n_cells).idxmax()]
N["hs_reichart_macrophage_groups"] = {"n_groups": int(len(gs)), "max_pct": r(100 * top.n / top.n_cells, 2),
                                      "max_state": top.cell_states, "max_disease": top.disease,
                                      "max_n_cells": int(top.n_cells), "n_cells": int(mp.n_cells.sum()),
                                      "n_donors": int(mp.donor_id.nunique())}
my = rc[rc.cell_type == "myeloid cell"]
gm = my.groupby(["cell_states", "disease"]).agg(n_cells=("n_cells", "sum"), n=("n_CCL24", "sum")).reset_index()
gm = gm[gm.n_cells >= MIN_CELLS]
top = gm.loc[(gm.n / gm.n_cells).idxmax()]
N["hs_reichart_myeloid_max"] = {"pct": r(100 * top.n / top.n_cells, 1), "state": top.cell_states,
                                "disease": top.disease, "n_cells": int(top.n_cells)}

k = rd("cells_hs_heart_infarction.tsv")
km = k[k.cell_type_original == "Myeloid"]
add("hs_kuppe_myeloid_control", "B", "human", "Kuppe 2022", "Myeloid nuclei, control", km[km.disease == "normal"],
    "CCL24", "donor_id")
add("hs_kuppe_myeloid_infarct", "B", "human", "Kuppe 2022", "Myeloid nuclei, infarcted",
    km[km.disease == "myocardial infarction"], "CCL24", "donor_id")
z = k.groupby("major_labl").agg(n_cells=("n_cells", "sum"), n=("n_CCL24", "sum"))
N["hs_kuppe_all_nuclei_zone_max_pct"] = r(100 * (z.n / z.n_cells).max(), 2)
N["hs_kuppe_n_nuclei"] = int(k.n_cells.sum())

for lab, study, ct, label in (("tms10x", "Tabula Muris Senis, droplet", "leukocyte", "Leukocytes (macrophage-like)"),
                              ("tmsss2", "Tabula Muris Senis, plate", "monocyte", "Monocytes (macrophage-like)")):
    t = rd(f"cells_mm_heart_{lab}.tsv")
    s = t[t.cell_type == ct]
    add(f"mm_{lab}_heart_{ct}", "B", "mouse", study, label, s, "Ccl24", "donor_id",
        marker_share(s, ["Cd68", "Adgre1", "C1qa", "Lyve1", "Timd4"]))
    bg = t[t.cell_type.isin(["fibroblast of cardiac tissue", "endothelial cell of coronary artery"])]
    N[f"mm_{lab}_heart_fib_endo"] = frac(bg.n_cells.sum(), bg.n_Ccl24.sum())
t = rd("cells_mm_heart_tmsss2.tsv")
s = t[t.cell_type == "macrophage"]
N["mm_tmsss2_heart_macrophage_label"] = frac(s.n_cells.sum(), s.n_Ccl24.sum()) | marker_share(s, ["Adgre1", "C1qa"])

# highest share in any cell type (at least 50 cells) of the five human liver and heart studies, by condition
mx = []
for f, ct, extra in (("cells_hs_liver_guilliams.tsv", "cell_type", ["suspension_type"]),
                     ("cells_hs_liver_andrews.tsv", "cell_type", ["suspension_type"]),
                     ("cells_hs_heart.tsv", "cell_type", ["suspension_type"]),
                     ("cells_hs_heart_cardiomyopathy.tsv", "cell_type", ["disease"]),
                     ("cells_hs_heart_infarction.tsv", "cell_type_original", ["disease"])):
    t = rd(f)
    if "is_primary_data" in t:
        t = t[t.is_primary_data.astype(str) == "True"]
    a = t.groupby([ct] + extra).agg(n_cells=("n_cells", "sum"), n=("n_CCL24", "sum")).reset_index()
    a = a[a.n_cells >= MIN_CELLS]
    mx.append(float((a.n / a.n_cells).max()))
N["hs_liver_heart_any_type_max_pct"] = r(100 * max(mx), 2)

# ---------------------------------------------------------------- human macrophages that do carry CCL24 (panel D)
m3 = ts3[ts3.cell_type == "macrophage"].groupby("tissue").agg(n_cells=("n_cells", "sum"), n_CCL24=("n_CCL24", "sum"),
                                                                 n_donors=("donor_id", "nunique")).reset_index()
m3 = m3[m3.n_cells >= MIN_CELLS]
for tis in ("spleen", "lymph node"):
    s = ts3[(ts3.cell_type == "macrophage") & (ts3.tissue == tis)]
    add("hs_ts_" + tis.replace(" ", "_"), "D", "human", "Tabula Sapiens", tis.capitalize() + " macrophages", s,
        "CCL24", "donor_id")
rest = m3[~m3.tissue.isin(["spleen", "lymph node", "liver"])]   # liver macrophages are in panel A
rf = rest.n_CCL24 / rest.n_cells
N["hs_ts_other_tissues"] = {"n_tissues": int(len(rest)), "max_pct": r(100 * rf.max(), 1),
                            "max_tissue": rest.tissue.iloc[int(rf.values.argmax())], "median_pct": r(100 * rf.median(), 2),
                            "pooled": frac(rest.n_cells.sum(), rest.n_CCL24.sum())}
for _, x in rest.iterrows():
    groups.append({"key": "hs_ts_other", "panel": "D", "species": "human", "study": "Tabula Sapiens",
                   "label": x.tissue} | frac(x.n_cells, x.n_CCL24))
ts5 = ts[(ts.assay == "10x 5' transcription profiling") & (ts.cell_type == "macrophage")]
for tis in ("spleen", "lymph node"):
    s = ts5[ts5.tissue == tis]
    N["hs_ts5_" + tis.replace(" ", "_")] = frac(s.n_cells.sum(), s.n_CCL24.sum()) | {"n_donors": int(s.donor_id.nunique())}

hl = rd("cells_hs_lung_hlca.tsv")
hl = hl[hl.is_primary_data.astype(str) == "True"]
am = hl[hl.cell_type == "alveolar macrophage"]
LUNG = {"normal": ("normal", "Normal lung"), "non-specific interstitial pneumonia": ("nsip", "NSIP"),
        "pulmonary sarcoidosis": ("sarcoidosis", "Sarcoidosis"),
        "hypersensitivity pneumonitis": ("hp", "Hypersensitivity pneumonitis"),
        "pulmonary fibrosis": ("fibrosis", "Pulmonary fibrosis"), "COVID-19": ("covid", "COVID-19"),
        "chronic obstructive pulmonary disease": ("copd", "COPD")}
for dis, (key, lab) in LUNG.items():
    add("hs_hlca_am_" + key, "D", "human", "Human lung cell atlas", lab, am[am.disease == dis], "CCL24", "donor_id",
        marker_share(am[am.disease == dis], ["MARCO", "C1QA"]))

# ---------------------------------------------------------------- bulk
b = rd("bulk_ccl24_summary.tsv")
N["bulk"] = {f"{o}_{s}": {"median": r(m, 3), "median2": r(m, 2), "min": r(lo, 3), "max": r(hi, 3), "n": int(n)}
             for o, s, m, lo, hi, n in zip(b.organ, b.species, b["median"], b["min"], b["max"], b.n)}
bb = b.set_index(["organ", "species"])["median"]
N["bulk"]["liver_mouse_over_human"] = r(bb[("liver", "mouse")] / bb[("liver", "human")], 0)
N["bulk"]["heart_mouse_over_human"] = r(bb[("heart", "mouse")] / bb[("heart", "human")], 0)

pd.DataFrame(groups).to_csv(RES / "fig_groups.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(donors).to_csv(RES / "fig_donors.tsv", sep="\t", index=False, float_format="%.6g")
(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=False, default=str) + "\n")
G = pd.DataFrame(groups)
log(G[["key", "species", "label", "n_cells", "n_ccl24", "pct2"]].to_string())
log("numbers.json written:", len(json.dumps(N, default=str)), "characters")
