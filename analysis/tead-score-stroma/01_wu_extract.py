"""Step 1. Per-cell counts of selected genes in the Wu et al. 2021 breast cancer single-cell atlas (GEO GSE176078).

Extracts the public tarball once into DATA/tead-score-stroma/intermediate/sc/, streams the sparse count matrix
(gene, cell, count; 1-based), and writes, for every cell, the counts of the genes below and the cell's total count.
The totals are checked against the authors' nCount_RNA column, so the denominator of counts per million is the same
as in the deposited metadata.

Outputs
  DATA/tead-score-stroma/intermediate/wu_cells.tsv.gz   one row per cell (100,064 cells): patient, author cell types,
                                                        selected gene counts, total counts
"""
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "tead-score-stroma"
TAR = DATA / SLUG / "dl" / "geo" / "GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz"
INT = DATA / SLUG / "intermediate"
SC = INT / "sc"
WANT = ["count_matrix_sparse.mtx", "count_matrix_genes.tsv", "count_matrix_barcodes.tsv", "metadata.csv"]
# The deposited gene list uses the older symbols CYR61 (now CCN1) and CTGF (now CCN2).
ALIAS = {"CYR61": "CCN1", "CTGF": "CCN2"}
GENES = ["CCN1", "CCN2", "ANKRD1", "AMOTL2",      # the four-gene TEAD activity score
         "ITGA3", "ERBB2", "ESR1",                # control genes expressed mainly in cancer cells
         "COL1A1", "DCN"]                         # control genes expressed mainly in fibroblasts

INT.mkdir(parents=True, exist_ok=True)
if not (SC / "extracted.ok").exists():
    SC.mkdir(parents=True, exist_ok=True)
    with tarfile.open(TAR) as t:
        for m in t:
            name = Path(m.name).name
            if m.isfile() and name in WANT:
                with t.extractfile(m) as src, open(SC / name, "wb") as dst:
                    while True:
                        b = src.read(1 << 24)
                        if not b:
                            break
                        dst.write(b)
    missing = [w for w in WANT if not (SC / w).exists()]
    if missing:
        raise FileNotFoundError(f"not in {TAR.name}: {missing}")
    (SC / "extracted.ok").write_text("ok\n")

genes = pd.read_csv(SC / "count_matrix_genes.tsv", header=None)[0].map(lambda g: ALIAS.get(g, g)).tolist()
cells = pd.read_csv(SC / "count_matrix_barcodes.tsv", header=None)[0].tolist()
meta = pd.read_csv(SC / "metadata.csv", index_col=0)
if list(meta.index) != cells:
    raise ValueError("barcode order differs between count_matrix_barcodes.tsv and metadata.csv")
gidx = {}
for g in GENES:
    hits = [i + 1 for i, x in enumerate(genes) if x == g]
    if len(hits) != 1:
        raise KeyError(f"{g}: {len(hits)} rows in the gene list")
    gidx[hits[0]] = g
print("gene rows", gidx, flush=True)

ng, nc = len(genes), len(cells)
tot = np.zeros(nc + 1)
sel = {g: np.zeros(nc + 1) for g in GENES}
n_entries = 0
with open(SC / "count_matrix_sparse.mtx") as fh:
    line = fh.readline()
    while line.startswith("%"):
        line = fh.readline()
    dims = [int(x) for x in line.split()]
    if dims[0] != ng or dims[1] != nc:
        raise ValueError(f"matrix dims {dims} do not match {ng} genes x {nc} cells")
    for ch in pd.read_csv(fh, sep=" ", header=None, names=["g", "c", "v"], chunksize=20_000_000,
                          dtype={"g": np.int32, "c": np.int32, "v": np.float64}):
        g, c, v = ch.g.values, ch.c.values, ch.v.values
        tot += np.bincount(c, weights=v, minlength=nc + 1)
        for gi, name in gidx.items():
            m = g == gi
            if m.any():
                sel[name] += np.bincount(c[m], weights=v[m], minlength=nc + 1)
        n_entries += len(ch)
        print("entries read", n_entries, flush=True)
if n_entries != dims[2]:
    raise ValueError(f"read {n_entries} entries, header says {dims[2]}")

out = pd.DataFrame({g: sel[g][1:] for g in GENES}, index=pd.Index(cells, name="cell"))
out["total"] = tot[1:]
if not np.allclose(out.total.values, meta.nCount_RNA.values):
    raise ValueError("per-cell totals differ from the deposited nCount_RNA")
out.insert(0, "patient", meta["orig.ident"].values)
out.insert(1, "subtype", meta["subtype"].values)
out.insert(2, "celltype_major", meta["celltype_major"].values)
out.insert(3, "celltype_minor", meta["celltype_minor"].values)
for g in GENES + ["total"]:
    if np.any(out[g].values != np.round(out[g].values)):
        raise ValueError(f"non-integer counts in {g}")
    out[g] = out[g].astype(np.int64)
out.to_csv(INT / "wu_cells.tsv.gz", sep="\t", compression={"method": "gzip", "mtime": 0})
print("cells", len(out), "patients", out.patient.nunique(), "entries", n_entries)
