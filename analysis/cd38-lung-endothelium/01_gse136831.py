"""CD38 in structural and reference cells of the human lung atlas of Adams et al. 2020 (GEO GSE136831), from raw UMIs.

Streams the 2.1 GB sparse matrix once (pigz | mawk), keeping every entry of alveolar type 1 and 2 cells, vascular and
lymphatic endothelial cells, B and plasma cells, and ciliated cells, as well as the total UMIs of every cell (checked against the
authors' nUMI). Cell identities, disease, and donor are the authors' labels.

Writes
  results/gse136831_cells.tsv.gz   one row per kept cell: identity, donor, disease, nUMI, CD38
  results/gse136831_genes.tsv.gz   per gene: summed counts in control ATII cells and control vascular endothelial cells
  results/gse136831_numi_check.tsv cells whose streamed total equals the metadata nUMI
"""
import subprocess
import tempfile

import numpy as np
import pandas as pd

from common import IN, RES, log

G = IN / "gse136831"
VE = ["VE_Capillary_A", "VE_Capillary_B", "VE_Arterial", "VE_Venous", "VE_Peribronchial"]
KEEP = ["ATII", "ATI", "Lymphatic", "B", "B_Plasma", "Ciliated"] + VE

genes = pd.read_csv(G / "GSE136831_AllCells.GeneIDs.txt.gz", sep="\t")
sym = genes["HGNC_EnsemblAlt_GeneID"].astype(str).values
meta = pd.read_csv(G / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz", sep="\t")
bc = pd.read_csv(G / "GSE136831_AllCells.cellBarcodes.txt.gz", header=None)[0].astype(str).values
if len(bc) != len(meta) or not (bc == meta.CellBarcode_Identity.astype(str).values).all():
    raise SystemExit("barcode file and metadata table are not in the same order")
keep_idx = np.flatnonzero(meta.Manuscript_Identity.isin(KEEP).values)
log("kept cells", len(keep_idx))

awk = r"""
BEGIN { while ((getline line < cols) > 0) keep[line] = 1 }
/^%/ { next }
!hdr { hdr = 1; print "H", $1, $2, $3 > "/dev/stderr"; next }
{ if ($2 != pc) { if (pc != "") print "T", pc, tot > "/dev/stderr"; pc = $2; tot = 0 } tot += $3 }
($2 in keep) { print $1, $2, $3 }
END { if (pc != "") print "T", pc, tot > "/dev/stderr" }
"""
with tempfile.TemporaryDirectory() as tmp:
    colfile = f"{tmp}/cols.txt"
    np.savetxt(colfile, keep_idx + 1, fmt="%d")
    cmd = (f"pigz -dc '{G / 'GSE136831_RawCounts_Sparse.mtx.gz'}' | mawk -v cols={colfile} '{awk}' "
           f"> {tmp}/entries.txt 2> {tmp}/totals.txt")
    log("streaming the count matrix")
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)
    side = pd.read_csv(f"{tmp}/totals.txt", sep=" ", header=None, names=["k", "a", "b", "c"])
    ent = pd.read_csv(f"{tmp}/entries.txt", sep=" ", header=None, names=["row", "col", "val"], dtype=np.int64)

hdr = side[side.k == "H"]
n_genes, n_cells, nnz = int(hdr.a.iloc[0]), int(hdr.b.iloc[0]), int(hdr.c.iloc[0])
if n_genes != len(genes) or n_cells != len(meta):
    raise SystemExit(f"matrix is {n_genes} x {n_cells}, tables have {len(genes)} genes and {len(meta)} cells")
tot = side[side.k == "T"].astype({"a": np.int64, "b": np.int64}).groupby("a").b.sum()
total = np.zeros(n_cells, dtype=np.int64)
total[tot.index.values - 1] = tot.values
same = int((total == meta.nUMI.values).sum())
log(f"matrix {n_genes} x {n_cells}, {nnz} entries; streamed totals equal nUMI in {same} of {n_cells} cells")
pd.DataFrame([{"cells": n_cells, "nnz": nnz, "total_equals_nUMI": same}]).to_csv(
    RES / "gse136831_numi_check.tsv", sep="\t", index=False)

hit = np.flatnonzero(sym == "CD38")
if len(hit) != 1:
    raise SystemExit(f"CD38: {len(hit)} rows")
sub = ent[ent.row == hit[0] + 1]
v = np.zeros(n_cells, dtype=np.int64)
np.add.at(v, sub.col.values - 1, sub.val.values)
meta["CD38"] = v
cells = meta.iloc[keep_idx][["CellBarcode_Identity", "Manuscript_Identity", "Subject_Identity", "Disease_Identity",
                             "nUMI", "CD38"]]
cells.sort_values(["Manuscript_Identity", "Disease_Identity", "Subject_Identity", "CellBarcode_Identity"]).to_csv(
    RES / "gse136831_cells.tsv.gz", sep="\t", index=False)

ctl = meta.Disease_Identity.values == "Control"
ident = meta.Manuscript_Identity.values
out = pd.DataFrame({"gene": sym})
for name, sel in [("at2", ident == "ATII"), ("ve", np.isin(ident, VE))]:
    cols = np.flatnonzero(ctl & sel) + 1
    e = ent[ent.col.isin(cols)]
    out[f"{name}_counts"] = np.bincount(e.row.values - 1, weights=e.val.values, minlength=n_genes).astype(np.int64)
    out[f"{name}_umis"] = int(meta.nUMI.values[cols - 1].sum())
    out[f"{name}_cells"] = len(cols)
out.to_csv(RES / "gse136831_genes.tsv.gz", sep="\t", index=False)
log("done")
