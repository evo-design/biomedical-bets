"""Step 03. CP in cell types of day-15 healing ear punches (GSE224433; Acomys and Mus, vehicle-treated "control"
groups and drug-treated groups), using the depositors' cell-type labels.

Streams the dense count table (genes x cells) once, keeping column totals and the CP and FAM171B rows, and pools
CPM by treatment group and cell type. Writes results/gse224433_groups.tsv.
"""
import gzip

import numpy as np
import pandas as pd

from common import DL, RES

meta = pd.read_csv(DL / "GSE224433_cell-metadata.txt.gz", sep="\t", index_col=0)
keep, tot = {}, None
with gzip.open(DL / "GSE224433_count_table.txt.gz", "rt") as f:
    cells = [h.strip('"') for h in f.readline().rstrip("\n").split("\t")]
    for line in f:
        g, rest = line.split("\t", 1)
        v = np.array(rest.rstrip("\n").split("\t"), dtype=float)
        tot = v if tot is None else tot + v
        g = g.strip('"').upper()
        if g in ("CP", "FAM171B"):
            keep[g] = v
if len(cells) == len(tot) + 1:
    cells = cells[1:]
assert len(cells) == len(tot), (len(cells), len(tot))
T = pd.Series(tot, index=cells)
K = pd.DataFrame(keep, index=cells)
m = meta.reindex(cells)
assert m["stim"].notna().all(), "cells without metadata"
rows = []
for (stim, ct), idx in m.groupby(["stim", "cell_type"]).groups.items():
    rows.append(dict(group=stim, cell_type=ct, cells=len(idx), cp_cpm=K.loc[idx, "CP"].sum() / T[idx].sum() * 1e6,
                     fam171b_cpm=K.loc[idx, "FAM171B"].sum() / T[idx].sum() * 1e6))
for stim, idx in m.groupby("stim").groups.items():
    rows.append(dict(group=stim, cell_type="all", cells=len(idx), cp_cpm=K.loc[idx, "CP"].sum() / T[idx].sum() * 1e6,
                     fam171b_cpm=K.loc[idx, "FAM171B"].sum() / T[idx].sum() * 1e6))
out = pd.DataFrame(rows).sort_values(["cell_type", "group"]).reset_index(drop=True)
out.to_csv(RES / "gse224433_groups.tsv", sep="\t", index=False, float_format="%.10g")
print(out.to_string())
