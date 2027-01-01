"""Alveolar ROR1 tables and the background of type 1 / type 2 reversals between human and mouse.

  GSE136831 (human)  per-donor pseudobulk CPM (summed ROR1 / summed nUMI) in ATI and ATII cells, donors with at least
                     10 cells of each type (also 3 and 20); pooled values per disease group.
  Census (human)     the same per dataset x donor x assay in normal lung tissue (organoids and cultures excluded), with
                     marker checks (AGER higher in type 1, SFTPC higher in type 2). Each donor counts once:
                     integrated atlases that pool donors of other studies (the integrated Human Lung Cell Atlas, which
                     re-uses GSE136831 donors and donors of other datasets here, and CellRef) are left out, and a donor
                     with groups from more than one assay or suspension type (or dataset of one collection) keeps the
                     group with the most alveolar cells (column `counted`). The same rule is used in
                     folr1-mouse-alveoli.
  Census (mouse)     pooled Ror1 per dataset, condition, age group, and cell type; per animal or stage group where both
                     cell types have at least 10 cells; a binomial test of type 1 counts against equal CPM.
  Background         1:1 orthologs expressed in both species (human >= 10 CPM in type 1 or type 2 cells; mouse >= 5 CPM,
                     or >= 10 CPM as a stricter floor): human type 1 over type 2 in control GSE136831 cells, mouse
                     type 2 over type 1 in uninjured adult Post-Flu mice and in adult LungMAP lungs, each at least
                     2-fold.

Writes results/gse136831_donors.tsv, results/gse136831_pooled.tsv, results/census_human_donors.tsv,
results/census_atlas_overlap.tsv,
results/census_mouse_groups.tsv, results/census_mouse_animals.tsv, results/background_genes.tsv,
results/background.tsv, results/background_mouse_reference.tsv.
"""
import numpy as np
import pandas as pd
from scipy.stats import binomtest

from common import IN, RES, cpm, log

# ---------------------------------------------------------------- GSE136831
a = pd.read_csv(RES / "gse136831_alveolar_cells.tsv.gz", sep="\t")
pooled = []
for (ident, dz), s in a.groupby(["Manuscript_Identity", "Disease_Identity"]):
    pooled.append({"identity": ident, "disease": dz, "n_cells": len(s), "n_donors": s.Subject_Identity.nunique(),
                   "ROR1_pos": int((s.ROR1 > 0).sum()), "ROR1_cpm": cpm(s.ROR1.sum(), s.nUMI.sum()),
                   "AGER_cpm": cpm(s.AGER.sum(), s.nUMI.sum()), "SFTPC_cpm": cpm(s.SFTPC.sum(), s.nUMI.sum())})
pd.DataFrame(pooled).to_csv(RES / "gse136831_pooled.tsv", sep="\t", index=False, float_format="%.6g")
don = []
for (subj, dz), s in a.groupby(["Subject_Identity", "Disease_Identity"]):
    t1, t2 = s[s.Manuscript_Identity == "ATI"], s[s.Manuscript_Identity == "ATII"]
    r = {"donor": subj, "disease": dz, "n_at1": len(t1), "n_at2": len(t2)}
    for g in ["ROR1", "AGER", "SFTPC"]:
        r[f"{g}_at1"] = cpm(t1[g].sum(), t1.nUMI.sum()) if len(t1) else np.nan
        r[f"{g}_at2"] = cpm(t2[g].sum(), t2.nUMI.sum()) if len(t2) else np.nan
    don.append(r)
don = pd.DataFrame(don).sort_values(["disease", "donor"])
don.to_csv(RES / "gse136831_donors.tsv", sep="\t", index=False, float_format="%.6g")
for k in (3, 10, 20):
    q = don[(don.n_at1 >= k) & (don.n_at2 >= k)]
    log(f"GSE136831 donors with >= {k} of each: {len(q)}, ROR1 AT1>AT2 in {int((q.ROR1_at1 > q.ROR1_at2).sum())}")

# ---------------------------------------------------------------- Census
ds = pd.read_csv(IN / "census" / "datasets.tsv", sep="\t")
h = pd.read_csv(IN / "census" / "cells_homo_sapiens.tsv.gz", sep="\t").merge(ds, on="dataset_id", how="left")
h["type"] = np.where(h.cell_type.str.contains("type 1|type I ", regex=True), "AT1", "AT2")
hn = h[(h.disease == "normal") & (h.tissue_type == "tissue") & (h.tissue_general == "lung")]
rows = []
for (dsid, donor, assay, susp), s in hn.groupby(["dataset_id", "donor_id", "assay", "suspension_type"]):
    t1, t2 = s[s.type == "AT1"], s[s.type == "AT2"]
    if len(t1) < 10 or len(t2) < 10:
        continue
    r = {"dataset_id": dsid, "collection": s.collection_name.iloc[0], "dataset": s.dataset_title.iloc[0],
         "donor": donor, "assay": assay, "suspension": susp, "n_at1": len(t1), "n_at2": len(t2)}
    for g in ["ROR1", "AGER", "RTKN2", "SFTPC", "LAMP3"]:
        r[f"{g}_at1"] = cpm(t1[g].sum(), t1.raw_sum.sum())
        r[f"{g}_at2"] = cpm(t2[g].sum(), t2.raw_sum.sum())
    rows.append(r)
hd = pd.DataFrame(rows)
hd["markers_ok"] = (hd.AGER_at1 > hd.AGER_at2) & (hd.SFTPC_at2 > hd.SFTPC_at1)
# Each donor counts once (same rule as folr1-mouse-alveoli). Integrated atlases that pool donors of other studies are
# left out; their donor IDs that match a GSE136831 subject or a donor of another dataset here are listed for the record.
# HLCA donor IDs carry the HLCA preprint DOI (10.1101/2022.03.10.483747) before the source donor ID.
INTEGRATED = {"9f222629-9e39-47d0-b83f-e08d610c7479": "The integrated Human Lung Cell Atlas",
              "eb499fd8-7000-419f-8854-926b9b61b11f": "Human CellCards Multi-Study CellRef 1.0 Atlas"}
HLCA_PREFIX = "homosapiens_None_2023_None_sikkemalisa_002_d10_1101_2022_03_10_483747"


def token(x):
    """Donor ID without the HLCA prefix and without trailing notes ('VUHD101 (We wrote ...)' -> 'VUHD101')."""
    x = str(x)
    x = x[len(HLCA_PREFIX):] if x.startswith(HLCA_PREFIX) else x
    return x.split()[0]


hd["integrated_atlas"] = hd.dataset_id.isin(INTEGRATED)
hd["donor_token"] = hd.donor.map(token)
subjects = set(a.Subject_Identity.astype(str))
others = hd[~hd.integrated_atlas]
ov = []
for _, x in hd[hd.integrated_atlas].iterrows():
    m = others[others.donor_token == x.donor_token]
    ov.append({"dataset_id": x.dataset_id, "atlas": INTEGRATED[x.dataset_id], "donor": x.donor,
               "donor_token": x.donor_token, "in_gse136831": x.donor_token in subjects,
               "in_other_dataset": " ; ".join(sorted(set(m.dataset_id))), "markers_ok": bool(x.markers_ok)})
ov = pd.DataFrame(ov)
ov.to_csv(RES / "census_atlas_overlap.tsv", sep="\t", index=False)
log("integrated-atlas groups left out:", len(ov), "matching a GSE136831 subject:", int(ov.in_gse136831.sum()),
    "matching a donor of another dataset:", int((ov.in_other_dataset != "").sum()))
hd["n_alveolar"] = hd.n_at1 + hd.n_at2
hd["donor_key"] = hd.collection + " | " + hd.donor_token
cand = hd[~hd.integrated_atlas & hd.markers_ok].sort_values(["n_alveolar", "dataset_id", "assay", "suspension"],
                                                            ascending=[False, True, True, True])
hd["counted"] = hd.index.isin(cand.drop_duplicates("donor_key").index)
hd = hd.sort_values(["collection", "dataset_id", "donor", "assay", "suspension"])
hd.to_csv(RES / "census_human_donors.tsv", sep="\t", index=False, float_format="%.6g")
ok = hd[hd.counted]
log(f"Census human donor groups {len(hd)}, counted donors {len(ok)}, ROR1 AT1>AT2 {int((ok.ROR1_at1 > ok.ROR1_at2).sum())}; "
    f"collections {ok.collection.nunique()}, datasets {ok.dataset_id.nunique()}")

m = pd.read_csv(IN / "census" / "cells_mus_musculus.tsv.gz", sep="\t").merge(ds, on="dataset_id", how="left")
# the pull stores gene columns under the human symbols; use mouse capitalization here
m = m.rename(columns={g: g[0] + g[1:].lower() for g in ["ROR1", "AGER", "RTKN2", "SFTPC", "LAMP3"]})
m["type"] = np.where(m.cell_type.str.contains("type 1|type I ", regex=True), "AT1", "AT2")
# adult: 6 weeks or older (Census stage labels such as "6-week-old stage", "3-month-old stage", "prime adult stage");
# Theiler stages, 7 days, and 2 and 4 weeks count as young
m["adult"] = m.development_stage.str.contains(r"month|prime adult|\b(?:[6-9]|1[0-9])-week", regex=True)
grp = []
for (title, assay, dz, adult), s in m.groupby(["dataset_title", "assay", "disease", "adult"]):
    t1, t2 = s[s.type == "AT1"], s[s.type == "AT2"]
    r = {"dataset": title, "assay": assay, "disease": dz, "adult": adult, "n_at1": len(t1), "n_at2": len(t2),
         "n_donors": s.donor_id.nunique()}
    for t, x in [("at1", t1), ("at2", t2)]:
        r[f"umis_{t}"] = int(x.raw_sum.sum())
        r[f"Ror1_{t}"] = int(x.Ror1.sum())
        r[f"Ror1_pos_{t}"] = int((x.Ror1 > 0).sum())
        r[f"Ror1_cpm_{t}"] = cpm(x.Ror1.sum(), x.raw_sum.sum()) if len(x) else np.nan
        r[f"Ager_cpm_{t}"] = cpm(x.Ager.sum(), x.raw_sum.sum()) if len(x) else np.nan
        r[f"Sftpc_cpm_{t}"] = cpm(x.Sftpc.sum(), x.raw_sum.sum()) if len(x) else np.nan
    if len(t1) and len(t2) and t2.Ror1.sum() > 0:
        p_at1 = t1.raw_sum.sum() / (t1.raw_sum.sum() + t2.raw_sum.sum())
        n = int(t1.Ror1.sum() + t2.Ror1.sum())
        r["expected_at1_if_equal"] = n * p_at1
        r["p_two_sided"] = binomtest(int(t1.Ror1.sum()), n, p_at1).pvalue
    grp.append(r)
grp = pd.DataFrame(grp).sort_values(["dataset", "assay", "disease", "adult"])
grp.to_csv(RES / "census_mouse_groups.tsv", sep="\t", index=False, float_format="%.6g")
log(grp.to_string())
an = []
for (title, donor, stage, dz), s in m.groupby(["dataset_title", "donor_id", "development_stage", "disease"]):
    t1, t2 = s[s.type == "AT1"], s[s.type == "AT2"]
    if len(t1) < 10 or len(t2) < 10:
        continue
    an.append({"dataset": title, "donor": donor, "stage": stage, "disease": dz, "adult": bool(s.adult.iloc[0]),
               "n_at1": len(t1), "n_at2": len(t2),
               "Ror1_at1": cpm(t1.Ror1.sum(), t1.raw_sum.sum()), "Ror1_at2": cpm(t2.Ror1.sum(), t2.raw_sum.sum()),
               "Ror1_counts_at1": int(t1.Ror1.sum()), "Ror1_counts_at2": int(t2.Ror1.sum()),
               "Ager_at1": cpm(t1.Ager.sum(), t1.raw_sum.sum()), "Ager_at2": cpm(t2.Ager.sum(), t2.raw_sum.sum()),
               "Sftpc_at1": cpm(t1.Sftpc.sum(), t1.raw_sum.sum()), "Sftpc_at2": cpm(t2.Sftpc.sum(), t2.raw_sum.sum())})
an = pd.DataFrame(an).sort_values(["dataset", "donor", "stage", "disease"])
an.to_csv(RES / "census_mouse_animals.tsv", sep="\t", index=False, float_format="%.6g")
log("mouse animal or stage groups:", len(an), "Ror1 AT1>AT2 in", int((an.Ror1_at1 > an.Ror1_at2).sum()))

# ---------------------------------------------------------------- background over 1:1 orthologs
hom = pd.read_csv(IN / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", usecols=[0, 2, 3])
hom.columns = ["key", "tax", "symbol"]
nn = hom.groupby(["key", "tax"]).size().unstack()
one = nn.index[(nn.get(9606) == 1) & (nn.get(10090) == 1)]
o2o = hom[hom.key.isin(one)].pivot(index="key", columns="tax", values="symbol").dropna()
o2o.columns = ["human", "mouse"]
o2o = o2o[~o2o.human.duplicated(keep=False) & ~o2o.mouse.duplicated(keep=False)]
hg = pd.read_csv(RES / "gse136831_alveolar_genes.tsv.gz", sep="\t")
hg = hg[~hg.gene.duplicated(keep=False)].set_index("gene")
mg = pd.read_csv(IN / "census" / "mouse_genes.tsv.gz", sep="\t")
mg = mg[~mg.gene.duplicated(keep=False)].set_index("gene")
# columns are dataset_id|disease|development_stage|cell_type|{counts,detected,umis,cells}; sum the uninjured adult
# groups of the Post-Flu series and the adult LungMAP group per cell type
title = ds.set_index("dataset_id").dataset_title
REF = {"postflu": "Mouse Post-Flu Time Series", "lungmap": "Developmental single-cell atlas of the murine lung"}
ADULT = r"month|prime adult|\b(?:[6-9]|1[0-9])-week"
parts = pd.DataFrame([c.split("|") for c in mg.columns], columns=["dataset_id", "disease", "stage", "cell_type",
                                                                    "what"], index=mg.columns)
parts["title"] = parts.dataset_id.map(title)
parts["type"] = np.where(parts.cell_type.str.contains("type 1|type I ", regex=True), "at1", "at2")
parts["adult"] = parts.stage.str.contains(ADULT, regex=True)
bg = o2o.assign(h_at1=o2o.human.map(hg.at1_counts / hg.at1_umis * 1e6),
                h_at2=o2o.human.map(hg.at2_counts / hg.at2_umis * 1e6))
mouse_ref = []
for name, ttl in REF.items():
    for t in ["at1", "at2"]:
        sel = parts[(parts.title == ttl) & (parts.disease == "normal") & parts.adult & (parts.type == t)]
        counts = mg[sel.index[sel.what == "counts"]].sum(axis=1)
        umis = mg[sel.index[sel.what == "umis"]].iloc[0].sum()
        cells = mg[sel.index[sel.what == "cells"]].iloc[0].sum()
        if umis == 0:
            raise SystemExit(f"no mouse cells for {name} {t}")
        bg[f"m_{name}_{t}"] = bg.mouse.map(counts / umis * 1e6)
        mouse_ref.append({"set": f"{name}_{t}", "cells": int(cells), "umis": int(umis),
                          "stages": ",".join(sorted(sel.stage.unique()))})
        log(mouse_ref[-1])
pd.DataFrame(mouse_ref).to_csv(RES / "background_mouse_reference.tsv", sep="\t", index=False)
bg = bg.dropna().copy()
eps = 1.0
bg["h_log2"] = np.log2((bg.h_at1 + eps) / (bg.h_at2 + eps))
bg["m_postflu_log2"] = np.log2((bg.m_postflu_at2 + eps) / (bg.m_postflu_at1 + eps))
bg["m_lungmap_log2"] = np.log2((bg.m_lungmap_at2 + eps) / (bg.m_lungmap_at1 + eps))
h_expr = (bg.h_at1 >= 10) | (bg.h_at2 >= 10)
m_max = bg[["m_postflu_at1", "m_postflu_at2", "m_lungmap_at1", "m_lungmap_at2"]].max(axis=1)
# expressed in human (>= 10 CPM in AT1 or AT2) and in mouse at a floor of 5 CPM (main) or 10 CPM (stricter) in AT1 or
# AT2 of either reference; ROR1 sits at 9.9 CPM in uninjured adult AT2 cells, between the two floors
out = []
for floor in (5, 10):
    bg[f"expr_{floor}"] = h_expr & (m_max >= floor)
    e = bg[bg[f"expr_{floor}"]]
    h1 = e[e.h_log2 >= 1]
    rev = h1[(h1.m_postflu_log2 >= 1) & (h1.m_lungmap_log2 >= 1)]
    out += [{"floor": floor, "set": "expressed_one_to_one", "n": len(e), "genes": ""},
            {"floor": floor, "set": "human_at1_ge_2fold", "n": len(h1), "genes": ""},
            {"floor": floor, "set": "mouse_at2_ge_2fold_both", "n": len(rev),
             "genes": ",".join(rev.sort_values("h_log2", ascending=False).human)}]
bg = bg.sort_values("human")
bg.to_csv(RES / "background_genes.tsv", sep="\t", index=False, float_format="%.6g")
ob = pd.DataFrame(out)
ob.to_csv(RES / "background.tsv", sep="\t", index=False)
log(ob.to_string())
log(bg[bg.human == "ROR1"].to_string())
