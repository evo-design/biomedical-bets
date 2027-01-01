#!/usr/bin/env python3
"""Per-cell counts for a gene panel, and gene-wide group statistics, from CELLxGENE h5ads (raw counts).

For each dataset this streams the raw count matrix (raw/X when present, else X) in row chunks with h5py, computes
every cell's total count over all features, and writes
  DATA/one-donor-heart/extract/<key>_cells.parquet   one row per selected cell: obs columns, total count, and the raw
                                                     count of every panel gene
  DATA/one-donor-heart/extract/<key>_genewide.parquet  for named groups of cells: per feature, the fraction of cells
                                                     with >= 1 count (frac_<group>) and the mean count per 10,000
                                                     (cp10k_<group>), with the group size (n_<group>)
Selected cells: every cell of the current Tabula Sapiens heart file; donor TSP12 in the Tabula Sapiens release 1
file; cardiomyocytes (cell_type matching "cardiac muscle", "cardiomyocyte" or "cardiac myocyte") elsewhere.

    python 01_extract.py N_PROCS [key ...]
"""
import os
import re
import sys
from multiprocessing import Pool
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

H5 = DATA / "one-donor-heart" / "cellxgene"
OUT = DATA / "one-donor-heart" / "extract"
CM_PAT = r"cardiac muscle|cardiomyocyte|cardiac myocyte"
PANEL = ["CLDN6", "AFP", "SALL4", "DLL3", "GPC2",                      # targets
         "TNNI1", "TNNI3", "TNNT2", "MYL7", "NPPA", "MYH1", "MYOD1",   # cardiomyocyte identity and maturity
         "LIN28A", "LIN28B", "XIST", "DDX3Y",                          # early-embryonic and sex-chromosome genes
         "MAGEA1", "MAGEA4", "MAGEC2", "CTAG1B", "CT83", "PRAME",      # classic cancer-testis antigens
         "APOA1", "APOA2", "TTR", "FGB", "APOH", "ALB",                # hepatic transcripts
         "KRT18", "KRT19", "MDK", "EPCAM"]
OBS = ["_index", "donor_id", "tissue", "cell_type", "assay", "is_primary_data", "disease", "development_stage",
       "suspension_type", "sex", "free_annotation"]
DATASETS = {
    "ts_current": "ts_heart_82197577.h5ad",
    "ts_v1": "53d208b0-2cfd-4366-9866-c3c6114081bc.h5ad",
    "lit": "d4e69e01-3ba2-4d6b-a15d-e7048f78f22e.h5ad",
    "kan": "d567b692-c374-4628-a508-8008f6778f22.h5ad",
    "reich": "65badd7a-9262-4fd1-9ce2-eb5dc0ca8039.h5ad",
    "eras": "4ed927e9-c099-49af-b8ce-a2652d069333.h5ad",
    "integ": "5500c673-1610-40a0-86d9-64d987ae50e6.h5ad",
}
CHUNK = int(os.environ.get("BB_CHUNK", "20000"))   # rows read per step


def rc(g):
    """Read an obs column (plain dataset or categorical group) as an object array of str."""
    if isinstance(g, h5py.Dataset):
        v = g[()]
        if v.dtype.kind in "SO":
            v = np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)
        return v.astype(str)
    cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][()]], dtype=object)
    codes = g["codes"][()]
    out = np.empty(len(codes), dtype=object)
    ok = codes >= 0
    out[ok] = cats[codes[ok]]
    out[~ok] = "nan"
    return out.astype(str)


def adult(stage):
    """True for development stages of people aged 18 or more (CELLxGENE HsapDv labels)."""
    s = stage.lower()
    if any(w in s for w in ("fetal", "embryo", "carnegie", "post-fertilization", "child", "infant", "newborn",
                            "adolescent", "month-old", "week-old")):
        return False
    m = re.match(r"^(\d+)-year-old", s)
    if m:
        return int(m.group(1)) >= 18
    m = re.match(r"^(\w+) decade", s)
    dec = {"second": 10, "third": 20, "fourth": 30, "fifth": 40, "sixth": 50, "seventh": 60, "eighth": 70,
           "ninth": 80}
    if m:
        return dec.get(m.group(1), 0) >= 20
    return ("adult" in s) or ("aged" in s) or ("80 year-old and over" in s)


def select(key, O):
    """Return (selected-row mask, {group name: row mask}) for a dataset."""
    cm = O.cell_type.str.contains(CM_PAT, case=False, regex=True).values
    tenx = O.assay.str.startswith("10x").values
    primary = O.is_primary_data.str.lower().isin(["true", "1"]).values
    if key == "ts_current":
        sel = np.ones(len(O), bool)
        groups = {"tsp12_cm10x": (O.donor_id.values == "TSP12") & cm & tenx}
    elif key == "ts_v1":
        sel = O.donor_id.values == "TSP12"
        groups = {"cm10x": sel & cm & tenx,
                  "fe10x": sel & tenx & (O.free_annotation.values == "Hepatocyte"),
                  "endo10x": sel & tenx & O.cell_type.str.contains("endothelial", case=False).values}
    else:
        sel = cm
        groups = {}
        if key in ("lit", "kan"):
            ad = O.development_stage.map(adult).values.astype(bool)
            groups = {"adult_normal_cm": cm & primary & ad & (O.disease.values == "normal")}
    return sel, groups


def extract(key):
    path = H5 / DATASETS[key]
    with h5py.File(path, "r") as f:
        O = pd.DataFrame({c: rc(f["obs"][c]) for c in OBS if c in f["obs"]})
        for c in OBS:
            if c not in O:
                O[c] = "nan"
        if "raw" in f and "X" in f["raw"]:
            XG, VG, src = f["raw"]["X"], f["raw"]["var"], "raw.X"
        else:
            XG, VG, src = f["X"], f["var"], "X"
        fname = rc(VG["feature_name"])
        ens = pd.Index(rc(VG[VG.attrs["_index"]])).str.replace(r"\.\d+$", "", regex=True).values
        nfeat = len(fname)
        pcol = {}
        for g in PANEL:
            hit = np.flatnonzero(fname == g)
            if len(hit) > 1:
                raise ValueError(f"{key}: {g} matches {len(hit)} features")
            if len(hit) == 0:
                print(f"WARNING {key}: panel gene {g} not measured", flush=True)
                continue
            pcol[g] = int(hit[0])
        lut = np.full(nfeat, -1, np.int64)
        for k, g in enumerate(pcol):
            lut[pcol[g]] = k
        pnames = list(pcol)

        sel, groups = select(key, O)
        gnames = list(groups)
        gid = np.full(len(O), -1, np.int64)
        for k, g in enumerate(gnames):
            if (gid[groups[g]] >= 0).any():
                raise ValueError(f"{key}: groups overlap")
            gid[groups[g]] = k
        rows_sel = np.flatnonzero(sel | (gid >= 0))
        lo, hi = int(rows_sel.min()), int(rows_sel.max()) + 1
        indptr = XG["indptr"][lo:hi + 1].astype(np.int64)
        n = len(O)
        tot = np.zeros(n)
        pan = np.zeros((n, len(pnames)), np.float32)
        nnz = np.zeros((len(gnames), nfeat))
        cps = np.zeros((len(gnames), nfeat))
        nonint = 0
        for s in range(lo, hi, CHUNK):
            e = min(hi, s + CHUNK)
            a, b = indptr[s - lo], indptr[e - lo]
            idx = XG["indices"][a:b].astype(np.int64)
            dat = XG["data"][a:b].astype(np.float64)
            rows = np.repeat(np.arange(s, e), np.diff(indptr[s - lo:e - lo + 1]))
            tot[s:e] = np.bincount(rows - s, weights=dat, minlength=e - s)
            nonint += int(np.sum(np.abs(dat - np.round(dat)) > 1e-6))
            k = lut[idx]
            m = k >= 0
            pan[rows[m], k[m]] = dat[m]
            g = gid[rows]
            for j in range(len(gnames)):
                mj = g == j
                if mj.any():
                    nnz[j] += np.bincount(idx[mj], minlength=nfeat)
                    cps[j] += np.bincount(idx[mj], weights=dat[mj] / tot[rows[mj]] * 1e4, minlength=nfeat)
        cells = O.loc[sel].copy()
        cells["total"] = tot[sel]
        for k, g in enumerate(pnames):
            cells[g] = pan[sel, k]
        cells["counts_source"] = src
        if key != "ts_v1":
            cells = cells.drop(columns=["_index"])
        cells.reset_index(drop=True).to_parquet(OUT / f"{key}_cells.parquet", index=False)
        if gnames:
            G = pd.DataFrame({"ensembl": ens, "symbol": fname})
            for j, g in enumerate(gnames):
                ng = int(groups[g].sum())
                G[f"n_{g}"] = ng
                G[f"frac_{g}"] = nnz[j] / ng
                G[f"cp10k_{g}"] = cps[j] / ng
            G.to_parquet(OUT / f"{key}_genewide.parquet", index=False)
        print(f"{key}: {src}; {n} cells, {int(sel.sum())} selected; groups "
              f"{ {g: int(groups[g].sum()) for g in gnames} }; non-integer values {nonint}", flush=True)
        if nonint:
            raise ValueError(f"{key}: counts are not integers")
    return key


if __name__ == "__main__":
    nproc = int(sys.argv[1])
    keys = sys.argv[2:] or list(DATASETS)
    OUT.mkdir(parents=True, exist_ok=True)
    with Pool(nproc) as p:
        for k in p.imap_unordered(extract, keys):
            print("done", k, flush=True)
