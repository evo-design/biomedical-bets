#!/usr/bin/env python3
"""Provenance step (run once, not part of run_all.sh): choose the CELLxGENE datasets this bet reads.

Scans the cell metadata (obs only, no counts) of every h5ad in a local copy of the CELLxGENE Census 2023-12-15
source files and writes, per dataset, the number of primary human tissue cells by tissue, disease and development
stage. 00_select_datasets.py turns this into cellxgene_datasets.tsv, the committed list of inputs.

    python 00_scan_obs.py SNAPSHOT_DIR OUT_DIR [N_PROCS]
"""
import os
import sys
from multiprocessing import Pool

import h5py
import numpy as np
import pandas as pd

try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem

SNAP, OUT = sys.argv[1], sys.argv[2]
NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 4
os.makedirs(OUT, exist_ok=True)
COLS = ["organism_ontology_term_id", "is_primary_data", "tissue_ontology_term_id", "tissue", "tissue_type",
        "disease_ontology_term_id", "disease", "development_stage"]


def col(f, name):
    if name not in f["obs"]:
        return None
    v = read_elem(f["obs"][name])
    return np.asarray(v.astype(str) if hasattr(v, "astype") else v).astype(str)


def scan(fn):
    ds = fn[:-5]
    out = f"{OUT}/{ds}.parquet"
    if os.path.exists(out):
        return ds, "cached"
    with h5py.File(f"{SNAP}/{fn}", "r") as f:
        d = {c: col(f, c) for c in COLS}
        n = len(next(v for v in d.values() if v is not None))
        if d["organism_ontology_term_id"] is None:
            org = f["uns"]["organism_ontology_term_id"][()] if "organism_ontology_term_id" in f["uns"] else b"NA"
            d["organism_ontology_term_id"] = np.repeat(org.decode() if isinstance(org, bytes) else str(org), n)
    for c in COLS:
        if d[c] is None:
            d[c] = np.repeat("NA", n)
    df = pd.DataFrame(d)
    g = df.groupby(COLS, observed=True).size().rename("n_cells").reset_index()
    g.insert(0, "dataset_id", ds)
    g.to_parquet(out + ".tmp", index=False)
    os.replace(out + ".tmp", out)
    return ds, str(len(df))


if __name__ == "__main__":
    files = sorted(f for f in os.listdir(SNAP) if f.endswith(".h5ad"))
    print("h5ad files", len(files), flush=True)
    if not files:
        raise SystemExit(f"no h5ad files in {SNAP}")
    with Pool(NPROC) as p:
        for ds, msg in p.imap_unordered(scan, files):
            print(ds, msg, flush=True)
    print("DONE", flush=True)
