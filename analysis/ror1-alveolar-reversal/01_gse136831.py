"""ROR1 in alveolar type 1 (ATI) and type 2 (ATII) cells of the human lung atlas of Adams et al. 2020 (GEO GSE136831),
from raw UMI counts.

Streams the 2.1 GB sparse matrix once (pigz | mawk), keeping every entry of the ATI and ATII cells and the total UMIs of
every cell, which are checked against the authors' nUMI. Cell identities, disease, and donor are the authors' labels.

Writes
  results/gse136831_alveolar_cells.tsv.gz   one row per ATI or ATII cell: donor, disease, nUMI, ROR1, AGER, SFTPC
  results/gse136831_alveolar_genes.tsv.gz   per gene: summed counts and cells detected in control ATI and ATII cells
  results/gse136831_numi_check.tsv          cells whose streamed total equals the metadata nUMI
"""
import subprocess
import tempfile

import numpy as np
import pandas as pd

from common import IN, RES, log

G = IN / "gse136831"
GENES = ["ROR1", "AGER", "SFTPC"]

genes = pd.read_csv(G / "GSE136831_AllCells.GeneIDs.txt.gz", sep="\t")
sym = genes["HGNC_EnsemblAlt_GeneID"].astype(str).values
meta = pd.read_csv(G / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz", sep="\t")
bc = pd.read_csv(G / "GSE136831_AllCells.cellBarcodes.txt.gz", header=None)[0].astype(str).values
if len(bc) != len(meta) or not (bc == meta.CellBarcode_Identity.astype(str).values).all():
    raise SystemExit("barcode file and metadata table are not in the same order")
alv_idx = np.flatnonzero(meta.Manuscript_Identity.isin(["ATI", "ATII"]).values)
log("alveolar cells", len(alv_idx))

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
    np.savetxt(colfile, alv_idx + 1, fmt="%d")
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

# per-cell values of the target genes
for g in GENES:
    hit = np.flatnonzero(sym == g)
    if len(hit) != 1:
        raise SystemExit(f"{g}: {len(hit)} rows in the gene table")
    sub = ent[ent.row == hit[0] + 1]
    v = np.zeros(n_cells, dtype=np.int64)
    np.add.at(v, sub.col.values - 1, sub.val.values)
    meta[g] = v
cols = ["CellBarcode_Identity", "Subject_Identity", "Disease_Identity", "Manuscript_Identity", "nUMI"] + GENES
alv = meta.iloc[alv_idx][cols].sort_values(["Manuscript_Identity", "Disease_Identity", "Subject_Identity",
                                            "CellBarcode_Identity"])
alv.to_csv(RES / "gse136831_alveolar_cells.tsv.gz", sep="\t", index=False)

# per-gene sums in control ATI and ATII cells (for the background of type 1 / type 2 reversals)
ctl = meta.Disease_Identity.values == "Control"
ident = meta.Manuscript_Identity.values
out = pd.DataFrame({"gene": sym})
for lab, name in [("ATI", "at1"), ("ATII", "at2")]:
    cells = np.flatnonzero(ctl & (ident == lab)) + 1
    e = ent[ent.col.isin(cells)]
    out[f"{name}_counts"] = np.bincount(e.row.values - 1, weights=e.val.values, minlength=n_genes).astype(np.int64)
    out[f"{name}_detected"] = np.bincount(e.row.values - 1, minlength=n_genes).astype(np.int64)
    out[f"{name}_umis"] = int(meta.nUMI.values[cells - 1].sum())
    out[f"{name}_cells"] = len(cells)
out.to_csv(RES / "gse136831_alveolar_genes.tsv.gz", sep="\t", index=False)
log("done")
