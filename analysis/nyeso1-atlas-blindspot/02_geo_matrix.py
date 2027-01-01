"""Step 2: the authors' published count matrix of the six runs (GEO GSE112013, Cell Ranger output, 6,490 cells), and an
approximate cell-type call from marker genes.

Writes
  results/geo_genes.tsv   per gene of interest: total molecules and cells with at least one molecule in the matrix
  results/geo_cells.tsv   per cell (matrix column): total molecules, marker-based cell class, and molecules of the genes
                          of interest
"""
import gzip
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, RES, write_tsv  # noqa: E402

GOI = ["CTAG1A", "CTAG1B", "CTAG2", "MAGEA4", "MAGEA3", "MAGEA6", "MAGEA2", "MAGEA2B", "SSX2", "SSX2B", "XAGE1A",
       "XAGE1B"]
# Marker genes for an approximate cell class (germ-cell stages after Guo et al. 2018, Fig. 1; somatic markers)
MARKERS = {
    "spermatogonia": ["ID4", "UTF1", "FGFR3", "TCF3", "DMRT1", "SALL4"],
    "spermatocytes": ["SYCP3", "SPO11", "DMC1", "PIWIL1", "TEX101"],
    "round spermatids": ["ACRV1", "SPACA1", "SPATA9", "TSSK6"],
    "elongating spermatids": ["PRM1", "PRM2", "TNP1", "TNP2"],
    "somatic": ["VIM", "DCN", "SOX9", "ACTA2", "VWF", "CD74", "STAR", "CYP17A1"],
}
NEED = set(GOI) | {g for v in MARKERS.values() for g in v}

path = DL / "geo" / "GSE112013_Combined_UMI_table.txt.gz"
rows = {}
with gzip.open(path, "rt") as f:
    cols = f.readline().rstrip("\n").split("\t")[1:]
    total = np.zeros(len(cols), dtype=np.int64)
    n_genes = 0
    for line in f:
        name, rest = line.split("\t", 1)
        v = np.fromstring(rest, dtype=float, sep="\t")
        if v.shape[0] != len(cols):
            raise ValueError(f"row {name}: {v.shape[0]} values for {len(cols)} cells")
        if not np.all(v == np.round(v)):
            raise ValueError(f"row {name}: non-integer counts")
        v = v.astype(np.int64)
        total += v
        n_genes += 1
        if name in NEED:
            rows[name] = v
missing = NEED - set(rows)
if missing - set(GOI):
    raise ValueError(f"marker genes missing from the matrix: {sorted(missing - set(GOI))}")
if missing:
    print(f"WARNING: genes of interest absent from the authors' matrix (reported as absent): {sorted(missing)}")
GOI_PRESENT = [g for g in GOI if g in rows]

# marker score: mean log1p(counts per 10,000) over the set, scaled by its standard deviation across cells; the class is
# the highest score
lognorm = {g: np.log1p(v / total * 1e4) for g, v in rows.items()}
scores = {}
for k, gs in MARKERS.items():
    s = np.mean([lognorm[g] for g in gs], axis=0)
    scores[k] = s / s.std()
names = list(MARKERS)
cls = np.array(names)[np.argmax(np.vstack([scores[k] for k in names]), axis=0)]

gene_rows = [dict(gene=g, in_matrix=1, molecules=int(rows[g].sum()), cells=int((rows[g] > 0).sum())) for g in GOI_PRESENT]
gene_rows += [dict(gene=g, in_matrix=0) for g in GOI if g not in rows]
gene_rows.append(dict(gene="_all_genes", molecules=int(total.sum()), cells=len(cols)))
gene_rows.append(dict(gene="_genes_in_matrix", molecules=n_genes, cells=len(cols)))
write_tsv(RES / "geo_genes.tsv", gene_rows)

cell_rows = []
for i in np.argsort(np.array(cols), kind="stable"):
    r = dict(matrix_column=cols[i], total_molecules=int(total[i]), cell_class=cls[i])
    for g in GOI_PRESENT:
        r[g] = int(rows[g][i])
    cell_rows.append(r)
write_tsv(RES / "geo_cells.tsv", cell_rows)
print(gene_rows)
print({k: int((cls == k).sum()) for k in names})
