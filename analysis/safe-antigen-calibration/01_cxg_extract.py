#!/usr/bin/env python3
"""Per-cell detection of 15 genes in CELLxGENE datasets, summed over groups of cells.

For each dataset in cellxgene_datasets.tsv this reads the raw counts (raw/X when present, else X) of the CELLxGENE
h5ad in chunks, computes every cell's total count over all features, and records which cells carry at least one
count of each gene in GENES. Cells kept: is_primary_data true, human, primary tissue (tissue_type "tissue"; in older
schemas, a tissue term without an "(organoid)" or "(cell culture)" suffix), total count > 0. Datasets whose counts
look normalised (non-integer with a maximum below 50) are skipped and reported. Genes are matched by Ensembl ID
(version stripped); a gene absent from a dataset's feature list is recorded as missing (NaN), not as zero.

Output per dataset, DATA/safe-antigen-calibration/cxg_groups/<dataset_id>.parquet: one row per group of cells sharing
tissue, cell type, disease, development stage, assay, author label (the Human Brain Cell Atlas "supercluster_term"
when present) and donor, with n_cells and nnz_<gene> (cells with at least one count).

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
H5 = DATA / "safe-antigen-calibration" / "cellxgene"
OUT = DATA / "safe-antigen-calibration" / "cxg_groups"
GENES = {"CEACAM5": "ENSG00000105388", "CA9": "ENSG00000107159", "ERBB2": "ENSG00000141736",
         "MAGEA12": "ENSG00000213401", "TNFRSF17": "ENSG00000048462", "PSCA": "ENSG00000167653",
         "MLANA": "ENSG00000120215", "PMEL": "ENSG00000185664", "CLDN18": "ENSG00000066405",
         "GPRC5D": "ENSG00000111291", "MAGEA4": "ENSG00000147381", "CTAG1B": "ENSG00000184033",
         "CTAG2": "ENSG00000126890", "WT1": "ENSG00000184937", "DLL3": "ENSG00000090932"}
GN = list(GENES)
KEY = ["tissue_ontology_term_id", "tissue", "cell_type_ontology_term_id", "cell_type", "disease_ontology_term_id",
       "disease", "development_stage", "assay", "author_label", "donor_id"]
CHUNK_NNZ = 25_000_000


def col(f, name, required=True):
    if name in f["obs"]:
        v = read_elem(f["obs"][name])
        return np.asarray(v.astype(str) if hasattr(v, "astype") else v).astype(str)
    if required:
        raise KeyError(f"obs column {name} missing")
    return None


def normalised(smp):
    nonint = bool(len(smp) and np.any(np.mod(smp, 1) != 0))
    return nonint, (nonint and float(smp.max()) < 50)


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
        lut = np.full(len(vidx), -1, np.int64)
        for k, g in enumerate(GN):
            hit = np.flatnonzero(vidx == GENES[g])
            if len(hit) > 1:
                raise ValueError(f"{ds}: {g} appears {len(hit)} times in var")
            if len(hit) == 1:
                lut[hit[0]] = k
        meta["genes_present"] = [g for k, g in enumerate(GN) if (lut == k).any()]
        prim = col(f, "is_primary_data") == "True"
        org = col(f, "organism_ontology_term_id", required=False)
        n_obs = len(prim)
        if org is None:
            uo = f["uns"]["organism_ontology_term_id"][()] if "organism_ontology_term_id" in f["uns"] else b"NA"
            uo = uo.decode() if isinstance(uo, bytes) else str(uo)
            human = np.full(n_obs, uo == "NCBITaxon:9606")
        else:
            human = org == "NCBITaxon:9606"
        tt = col(f, "tissue_type", required=False)
        tis = col(f, "tissue_ontology_term_id")
        tissue_ok = (tt == "tissue") if tt is not None else ~pd.Series(tis).str.contains(r"\(", regex=True).to_numpy()
        obs = pd.DataFrame({k: col(f, k) for k in KEY if k not in ("author_label", "donor_id")})
        auth = col(f, "supercluster_term", required=False)
        obs["author_label"] = auth if auth is not None else ""
        donor = col(f, "donor_id", required=False)
        obs["donor_id"] = donor if donor is not None else "NA"
        enc = Xg.attrs.get("encoding-type", "") if isinstance(Xg, h5py.Group) else "dense"
        if isinstance(enc, bytes):
            enc = enc.decode()
        meta["encoding"] = enc
        tot = np.zeros(n_obs, np.float64)
        pos = np.zeros((n_obs, len(GN)), bool)
        if enc == "csr_matrix":
            indptr = Xg["indptr"][:].astype(np.int64)
            nonint, skip = normalised(Xg["data"][: min(5_000_000, int(indptr[-1]))])
            if not skip:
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
                    m = (slot >= 0) & (data > 0)
                    pos[rows[m], slot[m]] = True
        elif enc == "csc_matrix":
            indptr = Xg["indptr"][:].astype(np.int64)
            nonint, skip = normalised(Xg["data"][: min(5_000_000, int(indptr[-1]))])
            if not skip:
                nnz = int(indptr[-1])
                for a in range(0, nnz, CHUNK_NNZ):
                    b = min(nnz, a + CHUNK_NNZ)
                    tot += np.bincount(Xg["indices"][a:b], weights=Xg["data"][a:b].astype(np.float64), minlength=n_obs)
                for j in np.flatnonzero(lut >= 0):
                    a, b = int(indptr[j]), int(indptr[j + 1])
                    d = Xg["data"][a:b]
                    pos[Xg["indices"][a:b][d > 0], lut[j]] = True
        elif enc == "dense":
            smp = Xg[: min(2000, n_obs)].ravel()
            nonint, skip = normalised(smp[smp != 0])
            if not skip:
                cols = np.flatnonzero(lut >= 0)
                for r0 in range(0, n_obs, 20000):
                    blk = Xg[r0:r0 + 20000].astype(np.float64)
                    tot[r0:r0 + len(blk)] = blk.sum(1)
                    pos[r0:r0 + len(blk), lut[cols]] = blk[:, cols] > 0
        else:
            raise NotImplementedError(f"{ds}: counts encoding {enc}")
    meta["noninteger_counts"] = bool(nonint)
    meta["n_obs"] = int(n_obs)
    if skip:
        meta["skipped"] = "counts look normalised"
        print(f"WARNING {ds}: skipped, counts look normalised", flush=True)
        json.dump(meta, open(meta_out, "w"), indent=1, sort_keys=True)
        return ds, "skipped"
    base = prim & human & tissue_ok
    keep = base & (tot > 0)
    meta["n_primary_tissue"] = int(base.sum())
    meta["n_kept"] = int(keep.sum())
    meta["n_zero_total"] = int((base & (tot <= 0)).sum())
    if keep.sum() == 0:
        print(f"WARNING {ds}: no primary human tissue cells with counts", flush=True)
    o = obs[keep].reset_index(drop=True)
    p = pos[keep]
    for k, g in enumerate(GN):
        o[f"nnz_{g}"] = p[:, k].astype(np.int64)
    agg = {"n_cells": ("disease", "size")}
    for g in GN:
        agg[f"nnz_{g}"] = (f"nnz_{g}", "sum")
    grp = o.groupby(KEY, observed=True, sort=True).agg(**agg).reset_index()
    for g in GN:  # genes not in this dataset's feature list are missing, not zero
        if g not in meta["genes_present"]:
            grp[f"nnz_{g}"] = np.nan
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
    todo = sorted(todo, key=lambda d: -os.path.getsize(H5 / f"{d}.h5ad"))  # largest first
    print("datasets to extract", len(todo), flush=True)
    with Pool(nproc, maxtasksperchild=1) as p:
        for ds, msg in p.imap_unordered(extract, todo):
            print(ds, msg, flush=True)
    print("DONE", flush=True)
