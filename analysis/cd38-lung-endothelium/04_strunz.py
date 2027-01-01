"""Cd38 in the mouse bleomycin time course of Strunz et al. 2020 (GEO GSE141259), from raw counts.

  WholeLung       all lung cells, PBS controls and bleomycin days 3 to 28 (authors' cell types)
  HighResolution  epithelial cells at high resolution, PBS and bleomycin days 2 to 54 (authors' cell types)
Library size is the cell's total count in the matrix.

Writes results/strunz_by_type.tsv: per data set x condition x cell type, cells, total, Cd38 sum and detection.
"""
import numpy as np
import pandas as pd
import scipy.io

from common import IN, RES, cpm, log

S = IN / "gse141259"
rows = []
for part in ["WholeLung", "HighResolution"]:
    bc = pd.read_csv(S / f"GSE141259_{part}_barcodes.txt.gz", header=None)[0].astype(str).values
    genes = pd.read_csv(S / f"GSE141259_{part}_genes.txt.gz", header=None)[0].astype(str).values
    M = scipy.io.mmread(str(S / f"GSE141259_{part}_rawcounts.mtx.gz")).tocsr()
    if M.shape == (len(genes), len(bc)):
        M = M.T.tocsr()
    if M.shape != (len(bc), len(genes)):
        raise SystemExit(f"{part}: matrix {M.shape}, {len(bc)} barcodes, {len(genes)} genes")
    vals = M.data[:100000]
    if not np.allclose(vals, np.round(vals)):
        raise SystemExit(f"{part}: counts are not integers")
    if part == "WholeLung":
        meta = pd.read_csv(S / f"GSE141259_{part}_cellinfo.csv.gz", index_col=0)
        cond = meta["grouping"].astype(str)
        ctype = meta["cell.type"].astype(str)
    else:
        meta = pd.read_csv(S / f"GSE141259_{part}_cellinfo.csv.gz", sep="\t").set_index("cell_barcode")
        cond = meta["time_point"].astype(str)
        ctype = meta["cell_type"].astype(str)
    if not (meta.index.astype(str).values == bc).all():
        raise SystemExit(f"{part}: barcode order differs from the cell table")
    lib = np.asarray(M.sum(axis=1)).ravel()
    cd = np.asarray(M[:, int(np.flatnonzero(genes == "Cd38")[0])].todense()).ravel()
    log(part, M.shape, sorted(cond.unique()))
    df = pd.DataFrame({"cond": cond.values, "ct": ctype.values, "lib": lib, "cd": cd})
    for (c, t), s in df.groupby(["cond", "ct"]):
        rows.append({"dataset": part, "condition": c, "cell_type": t, "n_cells": len(s), "total": int(s.lib.sum()),
                     "Cd38": int(s.cd.sum()), "Cd38_pos": int((s.cd > 0).sum()), "Cd38_cpm": cpm(s.cd.sum(), s.lib.sum())})
out = pd.DataFrame(rows).sort_values(["dataset", "condition", "cell_type"])
out.to_csv(RES / "strunz_by_type.tsv", sep="\t", index=False, float_format="%.6g")
log(out[out.cell_type.str.contains("AT2|ECs|VEC|endothel|B-lymph", case=False)].to_string())
