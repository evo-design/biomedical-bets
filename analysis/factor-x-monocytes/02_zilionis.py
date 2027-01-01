"""F10 detection in the Zilionis et al. 2019 lung tumor and blood single-cell data (GEO GSE127465), human and mouse.

The GEO matrices hold library-size-normalized counts; a zero there is a zero raw count, so the share of cells with a
value above zero is the share of cells with at least one F10 read. Cell classes are the authors' own ("Major cell type",
"Minor subset"). Writes results/zilionis_<species>_groups.tsv with cells and cells with F10 and marker genes per
patient (human) or biological replicate (mouse), tissue or condition, major class, and minor subset.
"""
import gzip

import numpy as np
import pandas as pd

from common import IN, RES, log

Z = IN / "zilionis"
GENES = {"human": ["F10", "CD14", "CD68", "C1QA", "PTPRC", "COL1A2"],
         "mouse": ["F10", "Cd14", "Cd68", "C1qa", "Ptprc", "Col1a2"]}
FILES = {"human": (54773, 41861, "GSE127465_human_cell_metadata_54773x25.tsv.gz", ["Patient", "Tissue"]),
         "mouse": (15939, 28205, "GSE127465_mouse_cell_metadata_15939x12.tsv.gz",
                   ["Biological replicate", "Tumor or healthy"])}

for sp, (ncell, ngene, meta_f, keys) in FILES.items():
    names = pd.read_csv(Z / f"GSE127465_gene_names_{sp}_{ngene}.tsv.gz", header=None)[0].astype(str).values
    if len(names) != ngene:
        raise SystemExit(f"{sp}: {len(names)} gene names, expected {ngene}")
    meta = pd.read_csv(Z / meta_f, sep="\t")
    if len(meta) != ncell:
        raise SystemExit(f"{sp}: {len(meta)} metadata rows, expected {ncell}")
    col = {}
    for g in GENES[sp]:
        hits = np.where(names == g)[0]
        if len(hits) != 1:
            raise SystemExit(f"{sp}: gene {g} found {len(hits)} times")
        col[int(hits[0]) + 1] = g  # the matrix is 1-based
    vals = {g: np.zeros(ncell) for g in GENES[sp]}
    with gzip.open(Z / f"GSE127465_{sp}_counts_normalized_{ncell}x{ngene}.mtx.gz", "rt") as fh:
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        dims = [int(x) for x in line.split()]
        if dims[:2] != [ncell, ngene]:
            raise SystemExit(f"{sp}: matrix dimensions {dims}, expected {ncell} x {ngene}")
        for chunk in pd.read_csv(fh, sep=" ", header=None, names=["r", "c", "v"], chunksize=5_000_000,
                                 dtype={"r": np.int32, "c": np.int32, "v": np.float64}):
            sub = chunk[chunk.c.isin(list(col))]
            for c, g in col.items():
                s = sub[sub.c == c]
                vals[g][s.r.values - 1] = s.v.values
    df = meta[keys + ["Major cell type", "Minor subset"]].copy()
    for g in GENES[sp]:
        df[g] = vals[g] > 0
    rows = []
    for key, sub in df.groupby(keys + ["Major cell type", "Minor subset"], sort=True):
        r = dict(zip(keys + ["major", "minor"], key))
        r["n_cells"] = len(sub)
        for g in GENES[sp]:
            r[f"n_{g}"] = int(sub[g].sum())
        rows.append(r)
    t = pd.DataFrame(rows).rename(columns={"Patient": "donor", "Biological replicate": "donor", "Tissue": "tissue",
                                          "Tumor or healthy": "tissue"})
    t.to_csv(RES / f"zilionis_{sp}_groups.tsv", sep="\t", index=False)
    log(sp, "cells", ncell, "groups", len(t), "cells with F10", int(df["F10"].sum()))
