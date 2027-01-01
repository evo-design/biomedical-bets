"""Cd38 in the young (3 months) and old (24 months) mouse lungs of Angelidis et al. 2019 (GEO GSE124872).

Reads the matrix exported by 05_angelidis_export.R (genes x cells, with names) and the authors' cell table, whose rows
are in the same order as the matrix columns (checked on the barcode part of every name). Library size is the cell's
total count.

Writes results/angelidis_by_type.tsv: per age x cell type, cells, mice, total, Cd38 sum and detection.
"""
import numpy as np
import pandas as pd
import scipy.io

from common import IN, RES, cpm, log

A = IN / "gse124872"
E = A / "export"
genes = open(E / "genes.txt").read().split()
cells = open(E / "cells.txt").read().split()
M = scipy.io.mmread(str(E / "matrix.mtx")).tocsc()
if M.shape != (len(genes), len(cells)):
    raise SystemExit(f"matrix {M.shape}, {len(genes)} genes, {len(cells)} cells")
meta = pd.read_csv(A / "GSE124872_Angelidis_2018_metadata.csv.gz", index_col=0)
suf_r = pd.Series(cells).str.split(":").str[-1].values
suf_m = pd.Series(meta.index.astype(str)).str.split(":").str[-1].values
if len(suf_r) != len(suf_m) or not (suf_r == suf_m).all():
    raise SystemExit("cell order of the matrix and the cell table differ")
lib = np.asarray(M.sum(axis=0)).ravel()
cd = np.asarray(M[genes.index("Cd38"), :].todense()).ravel()
df = pd.DataFrame({"age": meta.grouping.astype(str).values, "ct": meta.celltype.astype(str).values,
                   "mouse": meta.identifier.astype(str).values, "lib": lib, "cd": cd})
rows = []
for (age, ct), s in df.groupby(["age", "ct"]):
    rows.append({"age": age, "cell_type": ct, "n_cells": len(s), "n_mice": s.mouse.nunique(), "total": int(s.lib.sum()),
                 "Cd38": int(s.cd.sum()), "Cd38_pos": int((s.cd > 0).sum()), "Cd38_cpm": cpm(s.cd.sum(), s.lib.sum())})
out = pd.DataFrame(rows).sort_values(["age", "cell_type"])
out.to_csv(RES / "angelidis_by_type.tsv", sep="\t", index=False, float_format="%.6g")
log(out.to_string())
