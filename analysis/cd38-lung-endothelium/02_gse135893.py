"""CD38 in the lung single-cell study of Habermann et al. 2020 (GEO GSE135893; control and IPF lungs), from raw counts.

Streams the 1.0 GB sparse matrix once (pigz | mawk), keeping the CD38 entries and the total counts of every cell.
Cell types, diagnosis, and sample are the authors' labels in the metadata table (114,396 cells after their quality
filters); library size is the cell's total count in the matrix.

Writes results/gse135893_cells.tsv.gz: one row per annotated cell of the types used here (cell type, diagnosis,
sample, total, CD38), and results/gse135893_check.tsv.
"""
import subprocess

import numpy as np
import pandas as pd

from common import IN, RES, log

G = IN / "gse135893"
TYPES = ["AT2", "AT1", "Endothelial Cells", "Lymphatic Endothelial Cells", "B Cells", "Plasma Cells", "Ciliated"]

genes = pd.read_csv(G / "GSE135893_genes.tsv.gz", sep="\t", header=None)[0].astype(str).values
bc = pd.read_csv(G / "GSE135893_barcodes.tsv.gz", header=None)[0].astype(str).values
meta = pd.read_csv(G / "GSE135893_IPF_metadata.csv.gz", index_col=0)
hit = np.flatnonzero(genes == "CD38")
if len(hit) != 1:
    raise SystemExit(f"CD38: {len(hit)} rows")
row = int(hit[0]) + 1

awk = r"""
/^%/ { next }
!hdr { hdr = 1; print "H", $1, $2, $3; next }
{ if ($2 != pc) { if (pc != "") print "T", pc, tot; pc = $2; tot = 0 } tot += $3 }
($1 == r) { print "G", $1, $2, $3 }
END { if (pc != "") print "T", pc, tot }
"""
cmd = f"pigz -dc '{G / 'GSE135893_matrix.mtx.gz'}' | mawk -v r={row} '{awk}'"
log("streaming the count matrix")
out = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, capture_output=True, text=True).stdout
lines = [l.split() for l in out.splitlines()]
h = [l for l in lines if l[0] == "H"][0]
n_genes, n_cells, nnz = map(int, h[1:])
if n_genes != len(genes) or n_cells != len(bc):
    raise SystemExit(f"matrix is {n_genes} x {n_cells}, tables have {len(genes)} genes and {len(bc)} barcodes")
tot = pd.DataFrame([l[1:] for l in lines if l[0] == "T"], columns=["col", "total"]).astype(np.int64)
tot = tot.groupby("col").total.sum()
total = np.zeros(n_cells, dtype=np.int64)
total[tot.index.values - 1] = tot.values
cd = np.zeros(n_cells, dtype=np.int64)
for l in lines:
    if l[0] == "G":
        cd[int(l[2]) - 1] += int(l[3])
cells = pd.DataFrame({"barcode": bc, "total": total, "CD38": cd}).set_index("barcode")
missing = meta.index.difference(cells.index)
if len(missing):
    raise SystemExit(f"{len(missing)} annotated cells are not in the matrix")
m = meta.join(cells, how="left")
same = int((m.total == m.nCount_RNA).sum())
log(f"matrix {n_genes} x {n_cells}; annotated cells {len(m)}; total equals nCount_RNA in {same}")
pd.DataFrame([{"matrix_cells": n_cells, "annotated_cells": len(m), "total_equals_nCount_RNA": same}]).to_csv(
    RES / "gse135893_check.tsv", sep="\t", index=False)
m = m[m.celltype.isin(TYPES)].reset_index().rename(columns={"index": "barcode"})
m = m[["barcode", "celltype", "Diagnosis", "Sample_Name", "total", "CD38"]].sort_values(
    ["celltype", "Diagnosis", "Sample_Name", "barcode"])
m.to_csv(RES / "gse135893_cells.tsv.gz", sep="\t", index=False)
log(m.groupby(["celltype", "Diagnosis"]).agg(n=("CD38", "size"), cd38=("CD38", "sum"), tot=("total", "sum")).to_string())
