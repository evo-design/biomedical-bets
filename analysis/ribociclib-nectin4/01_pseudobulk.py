"""Pseudobulk the two FELINE single-nucleus RNA-seq series by patient, visit and cell type.

Streams each dense gene-by-nucleus count matrix once and sums the counts of every gene over the nuclei of each
(patient, visit, cell type) group.

  Series 1, GSE158724 (10x): malignant nuclei only; visit from the barcode prefix (S = day 0, M = day 14, E = day 180);
            arm from the GEO series matrix.
  Series 2, GSE211434: all annotated cell types; patient, day, arm and the deposited nCount_RNA from the cell table.

Writes DATA/ribociclib-nectin4/pseudobulk/{s1,s2}.npz (genes x groups int64 sums, gene symbols) and
{s1,s2}_groups.tsv (one row per group). Run through 01_pseudobulk.sbatch (about 5 minutes; the job requests 24 GB,
and peak use was under 2 GB).
"""
import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

GEO = DATA / "ribociclib-nectin4" / "dl" / "geo"
OUT = DATA / "ribociclib-nectin4" / "pseudobulk"
OUT.mkdir(parents=True, exist_ok=True)


def series_matrix_samples(path):
    """One row per GEO sample: title plus every 'key: value' characteristic."""
    titles, chars = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    rows = []
    for j, t in enumerate(titles):
        d = {"title": t}
        for c in chars:
            if ": " in c[j]:
                k, v = c[j].split(": ", 1)
                d[k] = v
        rows.append(d)
    return pd.DataFrame(rows)


def stream(path, nlab, group_of_cell, ngroups, tag):
    """Sum counts per group for every gene row of a gzipped dense matrix with `nlab` label columns."""
    p = subprocess.Popen(["pigz", "-dc", str(path)], stdout=subprocess.PIPE, bufsize=1 << 24)
    fh = p.stdout
    header = fh.readline().rstrip(b"\n").split(b"\t")
    cells = [h.decode() for h in header[nlab:]]
    grp = np.array([group_of_cell.get(c, -1) for c in cells], dtype=np.int64)
    keep = grp >= 0
    g = grp[keep]
    print(tag, "nuclei in matrix", len(cells), "annotated", int(keep.sum()), flush=True)
    if not keep.any():
        raise RuntimeError(f"{tag}: no matrix column matched the annotation")
    labels, sums = [], []
    for i, line in enumerate(fh):
        parts = line.rstrip(b"\n").split(b"\t", nlab)
        if len(parts) != nlab + 1:
            raise ValueError(f"{tag}: malformed row {i}")
        vals = np.fromstring(parts[nlab], dtype=np.int64, sep="\t")
        if vals.shape[0] != len(cells):
            raise ValueError(f"{tag}: row {i} has {vals.shape[0]} values, expected {len(cells)}")
        sums.append(np.bincount(g, weights=vals[keep], minlength=ngroups).round().astype(np.int64))
        labels.append([x.decode() for x in parts[:nlab]])
        if i % 4000 == 0:
            print(tag, "row", i, flush=True)
    if p.wait() != 0:
        raise RuntimeError(f"{tag}: pigz failed")
    ncell = np.bincount(g, minlength=ngroups)
    return labels, np.vstack(sums), ncell


# ------------------------------------------------------------------ series 1 (GSE158724, 10x, malignant nuclei only)
sm1 = series_matrix_samples(GEO / "GSE158724-GPL24676_series_matrix.txt.gz")
sm1 = sm1.set_index("title")
# FELINE arm letters: B is intermittent and C continuous ribociclib (series matrix "ribo schedule"); the page's per-arm
# changes rely on this mapping, and series 2 uses the same trial arm letters
sched = {a: set(d["ribo schedule"].dropna()) for a, d in sm1.groupby("treatment arm")}
if sched.get("B") != {"intermittent"} or sched.get("C") != {"continuous"} or sched.get("A"):
    raise ValueError(f"series 1: unexpected arm-to-schedule mapping {sched}")
ct1 = pd.read_csv(GEO / "GSE158724_10x.cell_types.txt.gz", sep="\t")
ct1.columns = ["cell", "celltype"]
ct1["sample"] = ct1["cell"].str.extract(r"^(P\d+_[SME])_")[0]
if ct1["sample"].isna().any():
    raise ValueError("series 1: barcodes without a patient_visit prefix")
keys1 = sorted(set(zip(ct1["sample"], ct1["celltype"])))
gid1 = {k: i for i, k in enumerate(keys1)}
cell2g1 = {c: gid1[(s, t)] for c, s, t in zip(ct1["cell"], ct1["sample"], ct1["celltype"])}
lab1, sums1, n1 = stream(GEO / "GSE158724_10x.counts.txt.gz", 1, cell2g1, len(keys1), "S1")
rows = []
for (s, t), i in gid1.items():
    meta = sm1.loc[s]
    rows.append({"group": i, "series": "S1", "patient": s.split("_")[0], "visit": s.split("_")[1],
                 "day": {"S": 0, "M": 14, "E": 180}[s.split("_")[1]], "arm": meta["treatment arm"],
                 "treatment": meta["treatment"], "days_treated_geo": int(meta["days treated"]),
                 "celltype": t, "n_cells": int(n1[i]), "ncount_sum": np.nan, "matrix_total": int(sums1[:, i].sum())})
g1 = pd.DataFrame(rows)
if not (g1["day"] == g1["days_treated_geo"]).all():
    raise ValueError("series 1: barcode visit and GEO 'days treated' disagree")
g1.drop(columns="days_treated_geo").to_csv(OUT / "s1_groups.tsv", sep="\t", index=False)
np.savez_compressed(OUT / "s1.npz", sums=sums1, symbol=np.array([x[0] for x in lab1], dtype=object))
print("S1 groups", len(g1), "total counts", int(sums1.sum()), flush=True)

# ------------------------------------------------------------------ series 2 (GSE211434, all cell types)
ct2 = pd.read_csv(GEO / "GSE211434_cell_types.txt.gz", sep="\t",
                  usecols=["CellID", "Patient", "Day", "Treatment", "TreatmentArm", "CellType", "nCount_RNA"])
ct2["key"] = ct2["Patient"] + "|" + ct2["Day"].astype(str) + "|" + ct2["CellType"]
keys2 = sorted(ct2["key"].unique())
gid2 = {k: i for i, k in enumerate(keys2)}
cell2g2 = dict(zip(ct2["CellID"], ct2["key"].map(gid2)))
lab2, sums2, n2 = stream(GEO / "GSE211434_counts.txt.gz", 3, cell2g2, len(keys2), "S2")
per = ct2.groupby("key").agg(n_annot=("CellID", "size"), ncount_sum=("nCount_RNA", "sum"),
                             arm=("TreatmentArm", "first"), treatment=("Treatment", "first"),
                             narm=("TreatmentArm", "nunique"))
if (per["narm"] > 1).any():
    raise ValueError("series 2: a group has more than one arm label")
pt_arm = ct2.groupby("Patient")["TreatmentArm"].nunique()
if (pt_arm > 1).any():
    raise ValueError(f"series 2: patients with more than one arm label: {list(pt_arm[pt_arm > 1].index)}")
rows = []
for k, i in gid2.items():
    p, d, t = k.split("|")
    rows.append({"group": i, "series": "S2", "patient": p, "visit": d, "day": int(d), "arm": per.loc[k, "arm"],
                 "treatment": per.loc[k, "treatment"], "celltype": t, "n_cells": int(n2[i]),
                 "ncount_sum": float(per.loc[k, "ncount_sum"]), "matrix_total": int(sums2[:, i].sum())})
g2 = pd.DataFrame(rows)
if not (g2["n_cells"].values == per.loc[keys2, "n_annot"].values).all():
    raise ValueError("series 2: some annotated nuclei are missing from the count matrix")
g2.to_csv(OUT / "s2_groups.tsv", sep="\t", index=False)
np.savez_compressed(OUT / "s2.npz", sums=sums2, symbol=np.array([x[2] for x in lab2], dtype=object),
                    ensembl=np.array([x[0] for x in lab2], dtype=object))
print("S2 groups", len(g2), "total counts", int(sums2.sum()), flush=True)
print("done", flush=True)
