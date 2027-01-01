"""Donor pseudo-bulks of endothelial CA4 and reference genes from the CELLxGENE Census endothelial pull.

Input: DATA/choroid-ca4/census/ (00_census_pull.py, 00_census_meta.py). Every (dataset, donor) pair that contains any
Census cell from an organoid or cell culture is dropped first. Lymphatic endothelium is excluded throughout, and so are
full-length (Smart-seq) assays, whose read counts cannot be summed with molecule counts. Two brain datasets that the
Census labels as whole cells come from single-nucleus studies and are counted as nuclei. A pseudo-bulk sums the raw
counts of all cells of one key and is kept if it has at least 20 cells; CP10K = summed gene counts / summed counts of
all genes x 10,000. A donor pseudo-bulk (brain_pb_donor.tsv) sums the donor's cells across all datasets before the
20-cell minimum is applied, so it can include datasets in which that donor has fewer than 20 cells.

Each donor counts once in every comparison. Donor IDs are study-specific, so a donor is a collection and donor ID;
IDs issued by a shared resource (Allen Institute H-numbers such as H18.30.002, and BrainSpan HSB-numbers) name the same
person in every collection and are merged across collections (results/brain_shared_donors.tsv lists them).

Outputs (results/):
  eye_pb.tsv             eye endothelium, all ages: dataset x donor x tissue x cell type x suspension
  eye_pb_adult.tsv       the same, adult donors only (sensitivity)
  eye_neighbours_pb.tsv  artery, arteriole and venule endothelium of the chorioretinal region summed per dataset x
                         donor x suspension (the neighboring vessels, one pseudo-bulk per donor)
  brain_pb.tsv           adult brain and spinal-cord endothelium: dataset x donor x suspension, with the collection
                         (per-dataset comparisons)
  brain_pb_coll.tsv      the same summed per collection x donor x suspension (per-collection comparisons)
  brain_pb_donor.tsv     the same summed per donor x suspension, shared donor IDs merged across collections (the
                         pooled brain reference), with the donor's collections and study group (collections linked by
                         a shared donor form one group)
  brain_shared_donors.tsv  donor IDs merged across brain collections
  class_pb.tsv           adult endothelial classes outside the eye (brain, muscle, heart and lung capillaries; arterial
                         and venous endothelium of all organs): class x donor x suspension
"""
import re

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import CENSUS, GENES, MIN_CELLS, RES

RES.mkdir(parents=True, exist_ok=True)
if not (CENSUS / "DONE").exists():
    raise SystemExit(f"{CENSUS}/DONE missing: run 00_census_pull.py first")
g = pd.read_csv(CENSUS / "groups.tsv", sep="\t", dtype={"donor_id": str}).sort_values("gid").reset_index(drop=True)
genes = pd.read_csv(CENSUS / "genes.tsv", sep="\t")
S = sp.load_npz(CENSUS / "sums.npz").tocsr()
if S.shape[0] != len(g) or not (g.gid.values == np.arange(len(g))).all():
    raise RuntimeError("groups.tsv and sums.npz do not match")
print("groups", len(g), "cells", int(g.n_cells.sum()), "genes", S.shape[1])

nt = pd.read_csv(CENSUS / "nontissue_dataset_donor.tsv", sep="\t", dtype=str)
if nt.empty:
    raise RuntimeError("empty non-tissue list")
drop = (g.dataset_id + "|" + g.donor_id).isin(set(nt.dataset_id + "|" + nt.donor_id))
print(f"non-tissue exclusion: {int(drop.sum())} groups, {int(g.n_cells[drop].sum())} cells, "
      f"{g.dataset_id[drop].nunique()} datasets")
summary = dict(n_groups=len(g), n_cells=int(g.n_cells.sum()), n_datasets=g.dataset_id.nunique(),
               excluded_groups=int(drop.sum()), excluded_cells=int(g.n_cells[drop].sum()),
               excluded_datasets=g.dataset_id[drop].nunique())
g = g[~drop & ~g.cell_type.str.contains("lymphatic", case=False)].copy()
# Full-length protocols (Smart-seq family) count reads rather than unique molecules, and their counts scale with
# transcript length; summed with droplet UMI counts they would dominate any pseudo-bulk they enter, so they are left out.
full_length = g.assay.str.contains("smart-seq", case=False)
print(f"full-length (Smart-seq) exclusion: {int(full_length.sum())} groups, {int(g.n_cells[full_length].sum())} cells")
summary["excluded_full_length_groups"] = int(full_length.sum())
summary["excluded_full_length_cells"] = int(g.n_cells[full_length].sum())
g = g[~full_length].copy()
# The Census labels these two brain datasets as whole cells, but their studies profiled nuclei: Johansen et al. 2023
# (Science, doi 10.1126/science.adf2359), droplet single-nucleus RNA-seq of neurosurgical cortex; Jakel et al. 2019
# (Nature, doi 10.1038/s41586-019-0903-2), single-nucleus RNA-seq of post-mortem white matter. They are counted as nuclei.
NUCLEI_LABELED_CELLS = ["4859642c-d155-437b-adf5-83ca6c1bef67", "dc30c3ec-46d6-4cd8-8ec1-b544a3d0f503"]
relabel = g.dataset_id.isin(NUCLEI_LABELED_CELLS) & (g.suspension_type == "cell")
if g.dataset_id[relabel].nunique() != len(NUCLEI_LABELED_CELLS):
    raise RuntimeError("datasets to relabel as nuclei not found")
print(f"relabeled as nuclei: {int(relabel.sum())} groups, {int(g.n_cells[relabel].sum())} cells")
summary["relabeled_nucleus_groups"] = int(relabel.sum())
summary["relabeled_nucleus_cells"] = int(g.n_cells[relabel].sum())
g.loc[relabel, "suspension_type"] = "nucleus"
pd.DataFrame([summary]).to_csv(RES / "census_summary.tsv", sep="\t", index=False)


def is_nonadult(st):
    st = st.lower()
    if re.search(r"fetal|embryo|post-fertilization|carnegie|newborn|infant|child|juvenile|pediatric|adolescent|theiler|"
                 r"postnatal day|\bp[0-9]+\b|\be[0-9]+(\.[0-9]+)?\b|pup", st):
        return True
    m = re.search(r"(\d+)-year-old", st)
    if m:
        return int(m.group(1)) < 18
    return bool(re.search(r"(\d+)-(month|week|day)-old", st)) or st.strip() == "postnatal stage"


g["adult"] = ~g.development_stage.map(is_nonadult)
g["tg"] = g.tissue_general.replace({"spinal cord": "brain"})
ds = pd.read_csv(CENSUS / "datasets.tsv", sep="\t").set_index("dataset_id")
g["collection"] = g.dataset_id.map(ds.collection_name)
if g.collection.isna().any():
    raise RuntimeError("datasets without a collection name")
# donor identity: study-specific IDs are matched within a collection only; resource-issued IDs across collections
shared_id = g.donor_id.str.match(r"^(?:H\d{2}\.\d{2}\.\d{3}|HSB\d+)$")
g["donor"] = g.donor_id.where(shared_id, g.collection + " | " + g.donor_id)

sym = genes.set_index("soma_joinid").feature_name.reindex(np.arange(S.shape[1])).values
col = {}
for i, s in enumerate(sym):
    if isinstance(s, str) and s not in col:
        col[s] = i
missing = [x for x in GENES if x not in col]
if missing:
    raise RuntimeError(f"genes missing from the Census var table: {missing}")
cols = np.array([col[x] for x in GENES])
tot_g = np.asarray(S.sum(axis=1)).ravel()


def pseudobulk(sub, key, sets=()):
    """Sum the groups of each key; columns named in `sets` are also kept as ' ; '-joined sorted unique values."""
    agg = dict(n_cells=("n_cells", "sum"), gids=("gid", list))
    agg.update({f"{c}s": (c, lambda v: " ; ".join(sorted(set(v)))) for c in sets})
    pb = sub.groupby(key, sort=True).agg(**agg).reset_index()
    pb = pb[pb.n_cells >= MIN_CELLS].reset_index(drop=True)
    rows = np.concatenate([np.full(len(x), i) for i, x in enumerate(pb.gids)])
    P = sp.csr_matrix((np.ones(len(rows)), (rows, np.concatenate(pb.gids.values))), shape=(len(pb), S.shape[0]))
    tot = P @ tot_g
    if (tot <= 0).any():
        raise RuntimeError("pseudo-bulk with zero counts")
    X = (P @ S[:, cols]).toarray()
    out = pb.drop(columns="gids")
    out["total_counts"] = tot
    for j, x in enumerate(GENES):
        out[x] = X[:, j] / tot * 1e4
    return out


eye = g[g.tissue_general == "eye"]
k_eye = ["dataset_id", "donor_id", "tissue", "cell_type", "suspension_type"]
pseudobulk(eye, k_eye).to_csv(RES / "eye_pb.tsv", sep="\t", index=False, float_format="%.6g")
pseudobulk(eye[eye.adult], k_eye).to_csv(RES / "eye_pb_adult.tsv", sep="\t", index=False, float_format="%.6g")
NEIGHBOURS = ["endothelial cell of artery", "endothelial cell of arteriole", "endothelial cell of venule"]
nb = eye[(eye.tissue == "chorioretinal region") & eye.cell_type.isin(NEIGHBOURS)]
nb = pseudobulk(nb, ["dataset_id", "donor_id", "tissue", "suspension_type"], sets=("cell_type",))
nb.to_csv(RES / "eye_neighbours_pb.tsv", sep="\t", index=False, float_format="%.6g")
print("neighboring-vessel pseudo-bulks", nb.groupby("suspension_type").size().to_dict())

brain = g[(g.tg == "brain") & g.adult]
b = pseudobulk(brain, ["dataset_id", "donor_id", "suspension_type"])
b["collection"] = b.dataset_id.map(ds.collection_name)
b.to_csv(RES / "brain_pb.tsv", sep="\t", index=False, float_format="%.6g")
print("brain_pb", b.groupby("suspension_type").size().to_dict())
bc = pseudobulk(brain, ["collection", "donor_id", "suspension_type"], sets=("dataset_id",))
bc.to_csv(RES / "brain_pb_coll.tsv", sep="\t", index=False, float_format="%.6g")
print("brain_pb_coll", bc.groupby("suspension_type").size().to_dict())
bd = pseudobulk(brain, ["donor", "suspension_type"], sets=("collection", "dataset_id"))
bd["n_collections"] = bd.collections.str.count(" ; ") + 1
# study groups: collections linked by a shared donor (in any suspension) form one group
parent = {c: c for c in brain.collection.unique()}


def root(c):
    while parent[c] != c:
        c = parent[c]
    return c


for cs in bd.collections:
    cl = cs.split(" ; ")
    for c in cl[1:]:
        parent[root(c)] = root(cl[0])
members = {}
for c in parent:
    members.setdefault(root(c), []).append(c)
gname = {c: " + ".join(sorted(members[root(c)])) for c in parent}
bd["study_group"] = bd.collections.str.split(" ; ").str[0].map(gname)
bd.to_csv(RES / "brain_pb_donor.tsv", sep="\t", index=False, float_format="%.6g")
sh = bd[bd.n_collections > 1][["donor", "suspension_type", "collections", "n_cells"]]
sh.to_csv(RES / "brain_shared_donors.tsv", sep="\t", index=False)
print("brain_pb_donor", bd.groupby("suspension_type").size().to_dict(), "merged across collections", len(sh))

rest = g[g.adult & (g.tissue_general != "eye") & ~g.tissue.str.contains("retina", case=False)]
cap = rest.cell_type == "capillary endothelial cell"
CLASSES = [
    ("Brain capillary EC", (rest.tg == "brain") & cap),
    ("Skeletal muscle capillary EC", (rest.tg == "musculature") & cap),
    ("Heart capillary EC", (rest.tg == "heart") & cap),
    ("Lung capillary EC", (rest.tg == "lung") & cap),
    ("Arterial EC, all organs", rest.cell_type.str.contains(r"\bartery\b|arteriole", case=False)),
    ("Venous EC, all organs", rest.cell_type.str.contains(r"\bvein\b|venule", case=False)),
]
ct = pd.concat([pseudobulk(rest[m].assign(ec_class=name), ["ec_class", "donor", "suspension_type"], sets=("dataset_id",))
                for name, m in CLASSES], ignore_index=True)
ct.to_csv(RES / "class_pb.tsv", sep="\t", index=False, float_format="%.6g")
print("class pseudo-bulks", ct.groupby(["ec_class", "suspension_type"]).size().to_dict())
