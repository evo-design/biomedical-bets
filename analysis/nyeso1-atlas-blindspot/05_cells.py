"""Step 5: per-cell view of the read-level test, restricted to the 6,490 cells in the authors' count matrix.

Each cell barcode of the alignments is matched to its matrix column (donor, barcode, replicate). For each marker-based
cell class, the share of cells with at least one molecule of a feature is computed twice: from every read on the
feature's exons, and from uniquely aligned reads only (what Cell Ranger and STARsolo count by default).

Writes results/cells_by_class.tsv and results/cells_summary.tsv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FEATURES, RES, write_tsv  # noqa: E402

geo = pd.read_csv(RES / "geo_cells.tsv", sep="\t")
geo = geo.rename(columns={c: "matrix_" + c for c in geo.columns if c not in ("matrix_column", "total_molecules", "cell_class")})
rc = pd.read_csv(RES / "reads_cells.tsv", sep="\t")
m = geo.merge(rc, on="matrix_column", how="left", validate="one_to_one")
feat_cols = [c for f in FEATURES for c in (f, f + "_unique")]
matched = int(m["run"].notna().sum())
m[feat_cols] = m[feat_cols].fillna(0).astype(int)

CLASSES = ["spermatogonia", "spermatocytes", "round spermatids", "elongating spermatids", "somatic"]
rows = []
for cls in CLASSES + ["all"]:
    sub = m if cls == "all" else m[m.cell_class == cls]
    r = dict(cell_class=cls, cells=len(sub))
    for f in FEATURES:
        r[f"{f}_cells_any"] = int((sub[f] > 0).sum())
        r[f"{f}_cells_unique"] = int((sub[f + "_unique"] > 0).sum())
        r[f"{f}_molecules_any"] = int(sub[f].sum())
        r[f"{f}_molecules_unique"] = int(sub[f + "_unique"].sum())
    rows.append(r)
write_tsv(RES / "cells_by_class.tsv", rows)

# cross-check: the matrix's own CTAG2 and CTAG1A+CTAG1B counts against the unique molecules found in the alignments
summ = dict(matrix_cells=len(geo), matrix_cells_with_alignment_barcode_hit=matched,
            matrix_CTAG2=int(geo["matrix_CTAG2"].sum()), alignments_CTAG2_unique_in_matrix_cells=int(m["CTAG2_unique"].sum()),
            matrix_CTAG1A_plus_CTAG1B=int(geo["matrix_CTAG1A"].sum() + geo["matrix_CTAG1B"].sum()),
            alignments_NYESO1_unique_in_matrix_cells=int(m["NY-ESO-1_unique"].sum()),
            alignments_NYESO1_any_in_matrix_cells=int(m["NY-ESO-1"].sum()))
write_tsv(RES / "cells_summary.tsv", [dict(quantity=k, value=v) for k, v in summ.items()])
print(pd.DataFrame(rows)[["cell_class", "cells", "NY-ESO-1_cells_any", "NY-ESO-1_cells_unique", "CTAG2_cells_any",
                          "MAGEA4_cells_any"]].to_string(index=False))
print(summ)
