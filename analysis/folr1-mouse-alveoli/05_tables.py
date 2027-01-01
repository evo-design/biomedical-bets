"""Alveolar FOLR1 tables from the single-cell inputs.

  GSE136831 (human)  per-donor pseudobulk CPM (summed FOLR1 / summed nUMI) in ATI and ATII cells; donors with at
                     least 10 cells of each type (also 3 and 20); pooled values per disease group.
  Census (human)     the same per dataset x donor x assay in normal lung tissue (organoids and cultures excluded), with
                     marker checks (AGER higher in type 1, SFTPC higher in type 2) and without the GSE136831 collection.
                     Each donor counts once: integrated atlases that pool donors of other studies (the integrated Human
                     Lung Cell Atlas, which re-uses GSE136831 donors and donors of other datasets here, and CellRef) are
                     left out, and a donor with groups from more than one assay or suspension type (or dataset of one
                     collection) keeps the group with the most alveolar cells (column `counted`). The same rule is used
                     in ror1-alveolar-reversal.
  Census (mouse)     pooled Folr1 per dataset, cell type, and condition; per animal or stage where cells allow.

Writes results/gse136831_donors.tsv, results/gse136831_pooled.tsv, results/census_human_donors.tsv,
results/census_atlas_overlap.tsv, results/census_mouse_groups.tsv, results/census_mouse_animals.tsv.
"""
import numpy as np
import pandas as pd

from common import IN, RES, cpm, log

# ---------------------------------------------------------------- GSE136831
a = pd.read_csv(RES / "gse136831_alveolar_cells.tsv.gz", sep="\t")
pooled = []
for (ident, dz), s in a.groupby(["Manuscript_Identity", "Disease_Identity"]):
    pooled.append({"identity": ident, "disease": dz, "n_cells": len(s), "n_donors": s.Subject_Identity.nunique(),
                   "FOLR1_pos": int((s.FOLR1 > 0).sum()), "FOLR1_cpm": cpm(s.FOLR1.sum(), s.nUMI.sum()),
                   "AGER_cpm": cpm(s.AGER.sum(), s.nUMI.sum()), "SFTPC_cpm": cpm(s.SFTPC.sum(), s.nUMI.sum()),
                   "umis": int(s.nUMI.sum())})
pd.DataFrame(pooled).to_csv(RES / "gse136831_pooled.tsv", sep="\t", index=False, float_format="%.6g")

don = []
for (subj, dz), s in a.groupby(["Subject_Identity", "Disease_Identity"]):
    t1, t2 = s[s.Manuscript_Identity == "ATI"], s[s.Manuscript_Identity == "ATII"]
    r = {"donor": subj, "disease": dz, "n_at1": len(t1), "n_at2": len(t2)}
    for g in ["FOLR1", "AGER", "SFTPC"]:
        r[f"{g}_at1"] = cpm(t1[g].sum(), t1.nUMI.sum()) if len(t1) else np.nan
        r[f"{g}_at2"] = cpm(t2[g].sum(), t2.nUMI.sum()) if len(t2) else np.nan
    r["FOLR1_det_at1"] = float((t1.FOLR1 > 0).mean()) if len(t1) else np.nan
    r["FOLR1_det_at2"] = float((t2.FOLR1 > 0).mean()) if len(t2) else np.nan
    don.append(r)
don = pd.DataFrame(don).sort_values(["disease", "donor"])
don.to_csv(RES / "gse136831_donors.tsv", sep="\t", index=False, float_format="%.6g")
for k in (3, 10, 20):
    q = don[(don.n_at1 >= k) & (don.n_at2 >= k)]
    log(f"GSE136831 donors with >= {k} of each: {len(q)}, FOLR1 AT1>AT2 in {int((q.FOLR1_at1 > q.FOLR1_at2).sum())}")

# ---------------------------------------------------------------- Census
ds = pd.read_csv(IN / "census" / "datasets.tsv", sep="\t")
h = pd.read_csv(IN / "census" / "cells_homo_sapiens.tsv.gz", sep="\t").merge(ds, on="dataset_id", how="left")
h["type"] = np.where(h.cell_type.str.contains("type 1|type I ", regex=True), "AT1", "AT2")
log(h.groupby(["collection_name", "tissue_type", "disease", "type"]).size().to_string())
# the collection that published GSE136831 is excluded so that this check is independent of it
gse = h.collection_doi.astype(str).str.contains("sciadv.aba1983", regex=False)
log("cells from the GSE136831 collection excluded:", int(gse.sum()))
hn = h[(h.disease == "normal") & (h.tissue_type == "tissue") & (h.tissue_general == "lung") & ~gse]
rows = []
for (dsid, donor, assay, susp), s in hn.groupby(["dataset_id", "donor_id", "assay", "suspension_type"]):
    t1, t2 = s[s.type == "AT1"], s[s.type == "AT2"]
    if len(t1) < 10 or len(t2) < 10:
        continue
    r = {"dataset_id": dsid, "collection": s.collection_name.iloc[0], "dataset": s.dataset_title.iloc[0],
         "donor": donor, "assay": assay, "suspension": susp, "n_at1": len(t1), "n_at2": len(t2)}
    for g in ["FOLR1", "AGER", "RTKN2", "SFTPC", "LAMP3"]:
        r[f"{g}_at1"] = cpm(t1[g].sum(), t1.raw_sum.sum())
        r[f"{g}_at2"] = cpm(t2[g].sum(), t2.raw_sum.sum())
    r["FOLR1_det_at1"] = float((t1.FOLR1 > 0).mean())
    r["FOLR1_det_at2"] = float((t2.FOLR1 > 0).mean())
    rows.append(r)
hd = pd.DataFrame(rows)
hd["markers_ok"] = (hd.AGER_at1 > hd.AGER_at2) & (hd.SFTPC_at2 > hd.SFTPC_at1)
# Each donor counts once (same rule as ror1-alveolar-reversal). Integrated atlases that pool donors of other studies are
# left out; their donor IDs that match a GSE136831 subject or a donor of another dataset here are listed for the record.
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
log(f"Census human donor groups: {len(hd)}, counted donors {len(ok)}, FOLR1 AT1>AT2 in "
    f"{int((ok.FOLR1_at1 > ok.FOLR1_at2).sum())}; collections {ok.collection.nunique()}, datasets {ok.dataset_id.nunique()}")

m = pd.read_csv(IN / "census" / "cells_mus_musculus.tsv.gz", sep="\t").merge(ds, on="dataset_id", how="left")
# the pull stores gene columns under the human symbols; use mouse capitalization here
m = m.rename(columns={g: g[0] + g[1:].lower() for g in ["FOLR1", "AGER", "RTKN2", "SFTPC", "LAMP3"]})
m["type"] = np.where(m.cell_type.str.contains("type 1|type I ", regex=True), "AT1", "AT2")
# adult: 6 weeks or older (Census stage labels such as "6-week-old stage", "3-month-old stage", "prime adult stage");
# Theiler stages, 7 days, and 2 and 4 weeks count as young
m["adult"] = m.development_stage.str.contains(r"month|prime adult|\b(?:[6-9]|1[0-9])-week", regex=True)
grp = []
for (title, assay, dz, adult, typ), s in m.groupby(["dataset_title", "assay", "disease", "adult", "type"]):
    grp.append({"dataset": title, "assay": assay, "disease": dz, "adult": adult, "type": typ, "n_cells": len(s),
                "n_donors": s.donor_id.nunique(), "umis": int(s.raw_sum.sum()), "Folr1": int(s.Folr1.sum()),
                "Folr1_pos": int((s.Folr1 > 0).sum()), "Folr1_cpm": cpm(s.Folr1.sum(), s.raw_sum.sum()),
                "Ager_cpm": cpm(s.Ager.sum(), s.raw_sum.sum()), "Sftpc_cpm": cpm(s.Sftpc.sum(), s.raw_sum.sum())})
grp = pd.DataFrame(grp).sort_values(["dataset", "assay", "disease", "adult", "type"])
grp.to_csv(RES / "census_mouse_groups.tsv", sep="\t", index=False, float_format="%.6g")
log(grp.to_string())
an = []
for (title, donor, stage, dz), s in m.groupby(["dataset_title", "donor_id", "development_stage", "disease"]):
    t1, t2 = s[s.type == "AT1"], s[s.type == "AT2"]
    an.append({"dataset": title, "donor": donor, "stage": stage, "disease": dz, "n_at1": len(t1), "n_at2": len(t2),
               "Folr1_at1": cpm(t1.Folr1.sum(), t1.raw_sum.sum()) if len(t1) else np.nan,
               "Folr1_at2": cpm(t2.Folr1.sum(), t2.raw_sum.sum()) if len(t2) else np.nan,
               "Folr1_pos_at1": int((t1.Folr1 > 0).sum()), "Folr1_pos_at2": int((t2.Folr1 > 0).sum()),
               "Folr1_counts_at1": int(t1.Folr1.sum()), "Folr1_counts_at2": int(t2.Folr1.sum())})
pd.DataFrame(an).sort_values(["dataset", "donor", "stage", "disease"]).to_csv(
    RES / "census_mouse_animals.tsv", sep="\t", index=False, float_format="%.6g")
log("done")
