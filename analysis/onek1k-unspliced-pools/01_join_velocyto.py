"""Join the public scBaseCount Velocyto counts of the OneK1K pools to the CELLxGENE annotation, by barcode within pool.

Each OneK1K pool was sequenced as one SRA experiment (SRX). scBaseCount (release 2025-02-25) provides one h5ad per
experiment, with spliced and unspliced count layers for every barcode its cell calling kept. The same 16-nt barcode
occurs in many pools, so a barcode row is joined to the CELLxGENE cell with the same barcode in the experiment's own
pool (pool numbers from the SRA sample titles, ENA read-run report). As a check of the join, every barcode row is also
paired with a cell of the same barcode in another pool (the lowest-numbered such pool), which should hold different
molecules.

Writes:
  <out>_cells.parquet      one row per barcode row of every experiment: experiment, pool, barcode, the joined
                           CELLxGENE annotation (empty when the barcode has no cell in its pool), the published counts
                           of the same barcode in another pool, and total spliced (S_total) and unspliced (U_total)
                           counts
  <out>_donor_gene.npz     donor x gene summed spliced (S) and unspliced (U) counts over joined rows
  <out>_join.json          counts of rows, cells, pools, and experiments in the join

usage: python3 01_join_velocyto.py <velocyto_dir> <files.tsv> <cellxgene.h5ad> <ena_read_run.tsv> <out_prefix>
Runs in about seven minutes on one core with about 15 GB of memory (SLURM step; see run_all.sh).
"""
import json
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

vdir, files_tsv, cxg_path, ena, outp = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
t0 = time.time()


def read_col(g, name):
    o = g[name]
    if isinstance(o, h5py.Group):  # categorical column
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in o["categories"][:]], dtype=object)
        codes = o["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
    v = o[:]
    if v.dtype.kind in ("S", "O"):
        v = np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)
    return v


def index_of(g):
    k = g.attrs.get("_index", "_index")
    return read_col(g, k.decode() if isinstance(k, bytes) else k)


# ---------------------------------------------------------------- experiments and pools
runs = pd.read_csv(ena, sep="\t")
runs["pool"] = runs["sample_title"].str.extract(r"pool (\d+)$")[0]
if runs["pool"].isna().any():
    raise RuntimeError("ENA sample titles without a pool number")
srx_pool = runs.drop_duplicates("experiment_accession").set_index("experiment_accession")["pool"].astype(int)
files = pd.read_csv(files_tsv, sep="\t")
if not (srx_pool.reindex(files.srx).values == files.pool.values).all():
    raise RuntimeError("pool numbers in the file list differ from the ENA sample titles")

# ---------------------------------------------------------------- CELLxGENE annotation
COLS = ["donor_id", "pool_number", "age", "sex", "cell_type", "development_stage", "is_primary_data", "nCount_RNA",
        "assay", "disease", "tissue"]
with h5py.File(cxg_path, "r") as f:
    cx = pd.DataFrame({c: read_col(f["obs"], c) for c in COLS})
    cx["cell"] = index_of(f["obs"])
cx["barcode"] = cx["cell"].astype(str).str.split("-").str[0]
cx["pool"] = cx["pool_number"].astype(int)
if cx.duplicated(["pool", "barcode"]).any():
    raise RuntimeError("barcodes repeated within a CELLxGENE pool")
print("CELLxGENE cells", len(cx), "pools", cx.pool.nunique(), "donors", cx.donor_id.nunique(), flush=True)
donors = np.array(sorted(cx.loc[cx.pool.isin(files.pool), "donor_id"].astype(str).unique()))
dpos = {x: i for i, x in enumerate(donors)}
nd = len(donors)
# for each barcode, the two lowest-numbered pools that hold it, to pair every row with a cell of another pool
cxs = cx.sort_values(["barcode", "pool"])
cxs["rank"] = cxs.groupby("barcode").cumcount()
first = cxs[cxs["rank"] == 0].set_index("barcode")[["pool", "nCount_RNA"]]
second = cxs[cxs["rank"] == 1].set_index("barcode")[["pool", "nCount_RNA"]].reindex(first.index)

# ---------------------------------------------------------------- per experiment
tabs, dgS, dgU, genes, symbols = [], None, None, None, None
for srx, pool in zip(files.srx, files.pool):
    with h5py.File(vdir / f"{srx}.h5ad", "r") as f:
        bc = np.array([str(x) for x in index_of(f["obs"])])
        g_ids = np.array([str(x) for x in read_col(f["var"], "gene_ids")])
        g_sym = np.array([str(x) for x in index_of(f["var"])])
        if genes is None:
            genes, symbols = g_ids, g_sym
            ng = len(genes)
            dgS, dgU = np.zeros((nd, ng)), np.zeros((nd, ng))
        elif not np.array_equal(genes, g_ids):
            raise RuntimeError(f"{srx}: gene list differs from the first experiment")
        if len(set(bc)) != len(bc):
            raise RuntimeError(f"{srx}: repeated barcodes")
        own = cx[cx.pool == pool].set_index("barcode")
        t = pd.DataFrame({"srx": srx, "pool": pool, "barcode": bc})
        t = t.join(own[COLS], on="barcode")
        t["matched"] = t["donor_id"].notna().values
        f1, f2 = first.reindex(bc), second.reindex(bc)  # use the second pool when the first is the row's own
        use2 = (f1["pool"] == pool).values
        t["pool_other"] = np.where(use2, f2["pool"].values, f1["pool"].values)
        t["nCount_RNA_other_pool"] = np.where(use2, f2["nCount_RNA"].values, f1["nCount_RNA"].values)
        dcode = np.array([dpos[x] if m else -1 for x, m in zip(t["donor_id"].astype(str), t["matched"])], np.int64)
        for layer, acc, col in [("spliced", dgS, "S_total"), ("unspliced", dgU, "U_total")]:
            g = f["layers"][layer]
            if g.attrs["encoding-type"] != "csc_matrix" or tuple(g.attrs["shape"]) != (len(bc), ng):
                raise RuntimeError(f"{srx}: unexpected {layer} layer")
            indptr = g["indptr"][:].astype(np.int64)
            idx = g["indices"][:].astype(np.int64)
            dat = g["data"][:].astype(np.float64)
            t[col] = np.bincount(idx, weights=dat, minlength=len(bc))
            gl = np.repeat(np.arange(ng, dtype=np.int64), np.diff(indptr))
            dc = dcode[idx]
            k = dc >= 0
            acc += np.bincount(dc[k] * ng + gl[k], weights=dat[k], minlength=nd * ng).reshape(nd, ng)
    tabs.append(t)
    print(srx, "pool", pool, "barcodes", len(bc), "joined", int(t.matched.sum()),
          "elapsed %.0fs" % (time.time() - t0), flush=True)

obs = pd.concat(tabs, ignore_index=True)
if obs["S_total"].sum() == 0 or obs["U_total"].sum() == 0:
    raise RuntimeError("no spliced or unspliced counts")
obs["pool_number"] = obs["pool_number"].astype("string")
for c in ["donor_id", "sex", "cell_type", "development_stage", "assay", "disease", "tissue", "is_primary_data"]:
    obs[c] = obs[c].astype("string")
obs.to_parquet(outp + "_cells.parquet", index=False)
np.savez_compressed(outp + "_donor_gene.npz", S=dgS.astype(np.float32), U=dgU.astype(np.float32),
                    donors=donors.astype(str), genes=genes.astype(str), symbols=symbols.astype(str))
counted = cx.pool.isin(files.pool)
info = {"experiments": int(len(files)), "pools_in_ena": int(srx_pool.nunique()),
        "barcode_rows": int(len(obs)), "rows_joined": int(obs.matched.sum()),
        "cxg_cells": int(len(cx)), "cxg_pools": int(cx.pool.nunique()), "cxg_donors": int(cx.donor_id.nunique()),
        "cxg_cells_in_counted_pools": int(counted.sum()),
        "cxg_donors_in_counted_pools": int(cx.loc[counted, "donor_id"].nunique()),
        "rows_with_other_pool_cell": int(obs["nCount_RNA_other_pool"].notna().sum())}
json.dump(info, open(outp + "_join.json", "w"), indent=1, sort_keys=True)
print(json.dumps(info, indent=1, sort_keys=True))
print("DONE elapsed %.0fs" % (time.time() - t0), flush=True)
