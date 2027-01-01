#!/usr/bin/env python3
"""Per-cell DLL3 (and comparison genes) in CELLxGENE datasets, summed over groups of cells.

For each dataset in cellxgene_datasets.tsv this reads the raw counts (raw/X when present, else X) of the CELLxGENE
h5ad in chunks, computes every cell's total count over all features, and counts the genes in GENES.
Cells kept: is_primary_data true, human, primary tissue (tissue_type "tissue"; in older schemas, a tissue term without
an "(organoid)" or "(cell culture)" suffix), an RNA assay (not ATAC, snmC-Seq or snm3C), total count > 0. Datasets whose counts look normalised (non-integer with
a maximum below 50) are skipped and reported.

Output per dataset, DATA/dll3-opcs/cxg_groups/<dataset_id>.parquet, one row per group of cells sharing tissue, cell
type, disease and development stage: n_cells, n_donors, sum_total (sum of per-cell totals), and per gene g
nnz_g (cells with >= 1 count), cp10k_g (sum over cells of count / total * 1e4) and umi_g (sum of counts).

    python 01_cxg_extract.py N_PROCS
"""
import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem

HERE = Path(__file__).resolve().parent
H5 = DATA / "dll3-opcs" / "cellxgene"
OUT = DATA / "dll3-opcs" / "cxg_groups"
GENES = {"DLL3": "ENSG00000090932", "EGFR": "ENSG00000146648", "PDGFRA": "ENSG00000134853",
         "OLIG2": "ENSG00000205927", "GPR17": "ENSG00000144230", "MOG": "ENSG00000204655",
         "AQP4": "ENSG00000171885", "SNAP25": "ENSG00000132639", "P2RY12": "ENSG00000169313",
         "CLDN5": "ENSG00000184113"}
GN = list(GENES)
KEY = ["tissue_ontology_term_id", "tissue", "cell_type_ontology_term_id", "cell_type", "disease_ontology_term_id",
       "disease", "development_stage"]
CHUNK_NNZ = 25_000_000


def col(f, name, required=True):
    if name in f["obs"]:
        v = read_elem(f["obs"][name])
        return np.asarray(v.astype(str) if hasattr(v, "astype") else v).astype(str)
    if required:
        raise KeyError(f"obs column {name} missing")
    return None


def extract(ds):
    out = OUT / f"{ds}.parquet"
    meta_out = OUT / f"{ds}.json"
    path = H5 / f"{ds}.h5ad"
    meta = {"dataset_id": ds}
    with h5py.File(path, "r") as f:
        if "raw" in f and "X" in f["raw"]:
            Xg, vg, meta["counts_source"] = f["raw"]["X"], f["raw"]["var"], "raw.X"
        else:
            Xg, vg, meta["counts_source"] = f["X"], f["var"], "X"
        vidx = pd.Index(np.asarray(read_elem(vg[vg.attrs["_index"]])).astype(str)).str.replace(r"\.\d+$", "", regex=True)
        nfeat = len(vidx)
        lut = np.full(nfeat, -1, np.int64)
        for k, g in enumerate(GN):
            hit = np.flatnonzero(vidx == GENES[g])
            if len(hit) > 1:
                raise ValueError(f"{ds}: {g} appears {len(hit)} times in var")
            if len(hit) == 1:
                lut[hit[0]] = k
        meta["genes_present"] = [g for k, g in enumerate(GN) if (lut == k).any()]
        if "DLL3" not in meta["genes_present"]:
            print(f"WARNING {ds}: DLL3 not among the measured features", flush=True)
        # cell metadata
        prim = col(f, "is_primary_data") == "True"
        org = col(f, "organism_ontology_term_id", required=False)
        n_obs = len(prim)
        human = np.ones(n_obs, bool) if org is None else (org == "NCBITaxon:9606")
        tt = col(f, "tissue_type", required=False)
        tis = col(f, "tissue_ontology_term_id")
        tissue_ok = (tt == "tissue") if tt is not None else ~pd.Series(tis).str.contains(r"\(", regex=True).to_numpy()
        assay = col(f, "assay")
        # chromatin and DNA methylation assays carry no RNA counts
        rna = ~pd.Series(assay).str.contains(r"ATAC|snmC-Seq|snm3C", case=False, regex=True).to_numpy()
        obs = pd.DataFrame({k: col(f, k) for k in KEY})
        donor = col(f, "donor_id", required=False)
        obs["donor_id"] = donor if donor is not None else "NA"
        # counts
        enc = Xg.attrs.get("encoding-type", "") if isinstance(Xg, h5py.Group) else "dense"
        if isinstance(enc, bytes):
            enc = enc.decode()
        meta["encoding"] = enc
        tot = np.zeros(n_obs, np.float64)
        cnt = np.zeros((n_obs, len(GN)), np.float64)
        if enc == "csr_matrix":
            indptr = Xg["indptr"][:].astype(np.int64)
            smp = Xg["data"][: min(5_000_000, int(indptr[-1]))]
            nonint = bool(len(smp) and np.any(np.mod(smp, 1) != 0))
            if nonint and float(smp.max()) < 50:
                meta["skipped"] = f"counts look normalised (sample max {float(smp.max()):.2f})"
            else:
                starts = [0]
                while starts[-1] < n_obs:
                    nxt = int(np.searchsorted(indptr, indptr[starts[-1]] + CHUNK_NNZ, side="right")) - 1
                    starts.append(min(n_obs, max(nxt, starts[-1] + 1)))
                for r0, r1 in zip(starts[:-1], starts[1:]):
                    a, b = int(indptr[r0]), int(indptr[r1])
                    data = Xg["data"][a:b].astype(np.float64)
                    ind = Xg["indices"][a:b]
                    rows = np.repeat(np.arange(r0, r1), np.diff(indptr[r0:r1 + 1]))
                    tot[r0:r1] = np.bincount(rows - r0, weights=data, minlength=r1 - r0)
                    slot = lut[ind]
                    m = slot >= 0
                    if m.any():
                        np.add.at(cnt, (rows[m], slot[m]), data[m])
        elif enc == "csc_matrix":
            indptr = Xg["indptr"][:].astype(np.int64)
            smp = Xg["data"][: min(5_000_000, int(indptr[-1]))]
            nonint = bool(len(smp) and np.any(np.mod(smp, 1) != 0))
            if nonint and float(smp.max()) < 50:
                meta["skipped"] = f"counts look normalised (sample max {float(smp.max()):.2f})"
            else:
                nnz = int(indptr[-1])
                for a in range(0, nnz, CHUNK_NNZ):
                    b = min(nnz, a + CHUNK_NNZ)
                    tot += np.bincount(Xg["indices"][a:b], weights=Xg["data"][a:b].astype(np.float64), minlength=n_obs)
                for j in np.flatnonzero(lut >= 0):
                    a, b = int(indptr[j]), int(indptr[j + 1])
                    np.add.at(cnt, (Xg["indices"][a:b], lut[j]), Xg["data"][a:b].astype(np.float64))
        elif enc == "dense":
            smp = Xg[: min(2000, n_obs)].ravel()
            smp = smp[smp != 0]
            nonint = bool(len(smp) and np.any(np.mod(smp, 1) != 0))
            if nonint and float(smp.max()) < 50:
                meta["skipped"] = f"counts look normalised (sample max {float(smp.max()):.2f})"
            else:
                cols = np.flatnonzero(lut >= 0)
                for r0 in range(0, n_obs, 20000):
                    blk = Xg[r0:r0 + 20000].astype(np.float64)
                    tot[r0:r0 + len(blk)] = blk.sum(1)
                    cnt[r0:r0 + len(blk), lut[cols]] = blk[:, cols]
        else:
            raise NotImplementedError(f"{ds}: counts encoding {enc}")
    meta["noninteger_counts"] = bool(nonint)
    meta["n_obs"] = int(n_obs)
    if "skipped" in meta:
        print(f"WARNING {ds}: skipped, {meta['skipped']}", flush=True)
        json.dump(meta, open(meta_out, "w"), indent=1, sort_keys=True)
        return ds, "skipped"
    keep = prim & human & tissue_ok & rna & (tot > 0)
    meta["n_kept"] = int(keep.sum())
    meta["n_zero_total"] = int((prim & human & tissue_ok & rna & (tot <= 0)).sum())
    meta["n_atac_dropped"] = int((prim & human & tissue_ok & ~rna).sum())
    if keep.sum() == 0:
        print(f"WARNING {ds}: no primary human tissue cells with counts", flush=True)
    o = obs[keep].reset_index(drop=True)
    t = tot[keep]
    c = cnt[keep]
    o["sum_total"] = t
    for k, g in enumerate(GN):
        o[f"nnz_{g}"] = (c[:, k] > 0).astype(np.int64)
        o[f"cp10k_{g}"] = c[:, k] / t * 1e4
        o[f"umi_{g}"] = c[:, k]
    agg = {"n_cells": ("sum_total", "size"), "n_donors": ("donor_id", "nunique"), "sum_total": ("sum_total", "sum")}
    for g in GN:
        for p in ("nnz", "cp10k", "umi"):
            agg[f"{p}_{g}"] = (f"{p}_{g}", "sum")
    grp = o.groupby(KEY, observed=True, sort=True).agg(**agg).reset_index()
    for g in GN:  # genes not in this dataset's feature list are missing, not zero
        if g not in meta["genes_present"]:
            for p in ("nnz", "cp10k", "umi"):
                grp[f"{p}_{g}"] = np.nan
    grp.insert(0, "dataset_id", ds)
    grp.to_parquet(str(out) + ".tmp", index=False)
    os.replace(str(out) + ".tmp", out)
    json.dump(meta, open(meta_out, "w"), indent=1, sort_keys=True)
    return ds, f"{meta['n_kept']} cells, {len(grp)} groups"


if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    man = pd.read_csv(HERE / "cellxgene_datasets.tsv", sep="\t")
    OUT.mkdir(parents=True, exist_ok=True)
    todo = man.dataset_id.tolist()
    if os.environ.get("BB_REUSE") == "1":  # development only: keep finished datasets
        todo = [d for d in todo if not (OUT / f"{d}.json").exists()]
    # largest files first so the pool finishes evenly
    todo = sorted(todo, key=lambda d: -os.path.getsize(H5 / f"{d}.h5ad"))
    print("datasets to extract", len(todo), flush=True)
    with Pool(nproc, maxtasksperchild=1) as p:
        for ds, msg in p.imap_unordered(extract, todo):
            print(ds, msg, flush=True)
    print("DONE", flush=True)
