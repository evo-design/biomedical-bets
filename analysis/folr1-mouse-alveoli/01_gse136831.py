"""FOLR1 in the human lung atlas of Adams et al. 2020 (GEO GSE136831), from raw UMI counts.

Streams the 2.1 GB sparse matrix once (pigz | mawk), keeping the nonzero entries of FOLR1 and two alveolar markers
(AGER for type 1, SFTPC for type 2 cells) and the total UMIs of every cell, which are checked against the authors' nUMI.
Cell identities, disease, and donor are the authors' labels.

Writes
  results/gse136831_alveolar_cells.tsv.gz   one row per ATI or ATII cell: donor, disease, nUMI, FOLR1, AGER, SFTPC
  results/gse136831_by_identity.tsv         per identity x disease: cells, donors, UMIs, FOLR1 sum and detection
  results/gse136831_numi_check.tsv          cells whose streamed total equals the metadata nUMI
"""
import io
import subprocess

import numpy as np
import pandas as pd

from common import IN, RES, cpm, log

G = IN / "gse136831"
GENES = ["FOLR1", "AGER", "SFTPC"]

genes = pd.read_csv(G / "GSE136831_AllCells.GeneIDs.txt.gz", sep="\t")
sym = genes["HGNC_EnsemblAlt_GeneID"].astype(str).values
rows = {}
for g in GENES:
    hit = np.flatnonzero(sym == g)
    if len(hit) != 1:
        raise SystemExit(f"{g}: {len(hit)} rows in the gene table")
    rows[g] = int(hit[0]) + 1  # Matrix Market rows are 1-based
log("gene rows", rows)

meta = pd.read_csv(G / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz", sep="\t")
bc = pd.read_csv(G / "GSE136831_AllCells.cellBarcodes.txt.gz", header=None)[0].astype(str).values
if len(bc) != len(meta) or not (bc == meta.CellBarcode_Identity.astype(str).values).all():
    raise SystemExit("barcode file and metadata table are not in the same order")

# One pass: print G lines for the selected genes and one T line (column, total) per run of a column.
awk = r"""
BEGIN { n = split(rows, a, ","); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
/^%/ { next }
!hdr { hdr = 1; print "H", $1, $2, $3; next }
{ if ($2 != pc) { if (pc != "") print "T", pc, tot; pc = $2; tot = 0 } tot += $3 }
($1 in keep) { print "G", $1, $2, $3 }
END { if (pc != "") print "T", pc, tot }
"""
cmd = (f"pigz -dc '{G / 'GSE136831_RawCounts_Sparse.mtx.gz'}' | "
       f"mawk -v rows={','.join(str(r) for r in rows.values())} '{awk}'")
log("streaming the count matrix")
out = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, capture_output=True, text=True).stdout
lines = [l.split() for l in out.splitlines()]
hdr = [l for l in lines if l[0] == "H"]
if len(hdr) != 1:
    raise SystemExit("matrix header not found")
n_genes, n_cells, nnz = map(int, hdr[0][1:])
if n_genes != len(genes) or n_cells != len(meta):
    raise SystemExit(f"matrix is {n_genes} x {n_cells}, tables have {len(genes)} genes and {len(meta)} cells")
log("matrix", n_genes, n_cells, nnz)

tot = pd.DataFrame([l[1:] for l in lines if l[0] == "T"], columns=["col", "total"]).astype(np.int64)
tot = tot.groupby("col").total.sum()
total = np.zeros(n_cells, dtype=np.int64)
total[tot.index.values - 1] = tot.values
ent = pd.DataFrame([l[1:] for l in lines if l[0] == "G"], columns=["row", "col", "val"]).astype(np.int64)
inv = {r: g for g, r in rows.items()}
for g in GENES:
    meta[g] = 0
for r, sub in ent.groupby("row"):
    v = np.zeros(n_cells, dtype=np.int64)
    np.add.at(v, sub.col.values - 1, sub.val.values)
    meta[inv[r]] = v
meta["stream_total"] = total
same = int((meta.stream_total == meta.nUMI).sum())
log(f"streamed totals equal nUMI in {same} of {n_cells} cells")
pd.DataFrame([{"cells": n_cells, "nnz": nnz, "total_equals_nUMI": same}]).to_csv(
    RES / "gse136831_numi_check.tsv", sep="\t", index=False)

cols = ["CellBarcode_Identity", "Subject_Identity", "Disease_Identity", "Manuscript_Identity", "nUMI"] + GENES
alv = meta[meta.Manuscript_Identity.isin(["ATI", "ATII"])][cols]
alv = alv.sort_values(["Manuscript_Identity", "Disease_Identity", "Subject_Identity", "CellBarcode_Identity"])
alv.to_csv(RES / "gse136831_alveolar_cells.tsv.gz", sep="\t", index=False)
log("alveolar cells", alv.groupby(["Manuscript_Identity", "Disease_Identity"]).size().to_dict())

rows_out = []
for (ident, dz), s in meta.groupby(["Manuscript_Identity", "Disease_Identity"]):
    rows_out.append({"identity": ident, "disease": dz, "n_cells": len(s), "n_donors": s.Subject_Identity.nunique(),
                     "umis": int(s.nUMI.sum()), "FOLR1": int(s.FOLR1.sum()), "FOLR1_pos": int((s.FOLR1 > 0).sum()),
                     "FOLR1_cpm": cpm(s.FOLR1.sum(), s.nUMI.sum())})
pd.DataFrame(rows_out).sort_values(["identity", "disease"]).to_csv(RES / "gse136831_by_identity.tsv", sep="\t",
                                                                    index=False, float_format="%.6g")
log("done")
