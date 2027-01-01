"""Pull raw counts of 26 genes for human myeloid cells from the CELLxGENE Census (a cached download step).

    python 00_census_pull.py              # full pull into DATA/rasgef1c-microglia/census/, restartable by chunk
    python 00_census_pull.py --no-merge   # fill the chunk files only (used to help a pull already in progress)
    python 00_census_pull.py --test       # small smoke test (Hofbauer cells only, 100 cells per group) into census_test/

Census release 2025-11-08 (long-term support), Homo sapiens, primary data (is_primary_data), 10x assays, every cell type
whose label contains a myeloid word (common.MYELOID_KW: microglial, macrophage, monocyte, Kupffer, Hofbauer, dendritic,
Langerhans, neutrophil, mast cell). All diseases and all tissue types (tissue, organoid, cell culture) are kept and
recorded. A sampling group is dataset x cell type x suspension type x tissue_general x tissue_type x disease; up to
3,000 cells per group are kept at random (numpy default_rng(7) over cells sorted by soma_joinid). Outputs:
cells.tsv.gz (one row per kept cell, with raw_sum, the total count of the cell over all genes), genes.tsv, and
counts.npz (cells x genes, raw counts, rows in the order of cells.tsv.gz), then DONE. Needs cellxgene_census (1.18.0).

Reading scattered cells from the Census is slow (about 2 s per 2,048-cell block touched, latency-bound), so the cells
are read in parts of 10,000 by $SLURM_CPUS_PER_TASK worker processes (one Census handle each). Parts are written as
they finish and assembled into 100,000-cell chunk files, so an interrupted run resumes where it stopped. Each worker
uses 64 MB TileDB read buffers (with the default 1 GB buffers, 16 workers used about 96 GB and some parts were lost
without an error). If a worker dies, the run now stops with an error (rerun it to resume) instead of waiting forever.
"""
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed
import os
import re
import sys
import time

import numpy as np
import scipy.sparse as sp

from common import CENSUS, CENSUS_VERSION, CAP, SEED, GENES, MYELOID_KW

TEST = "--test" in sys.argv
MERGE = "--no-merge" not in sys.argv
OD = str(CENSUS) + ("_test" if TEST else "")
CH = 100000      # cells per chunk file
SUB = 10000      # cells per part read by one worker
KEY = ["dataset_id", "cell_type", "suspension_type", "tissue_general", "tissue_type", "disease"]
COLS = ["soma_joinid", "dataset_id", "assay", "suspension_type", "cell_type", "tissue_general", "tissue", "tissue_type",
        "disease", "donor_id", "development_stage", "raw_sum"]
BUF = 64 * 1024**2   # TileDB read buffer per column, bytes
_CENSUS = None   # kept referenced so that the handle stays open in each worker
_X = None


def choose_cells(census):
    exp = census["census_data"]["homo_sapiens"]
    scc = census["census_info"]["summary_cell_counts"].read().concat().to_pandas()
    scc = scc[(scc.organism.astype(str) == "homo_sapiens") & (scc.category.astype(str) == "cell_type")]
    cts = sorted({str(x) for x in scc.label if any(k in str(x).lower() for k in MYELOID_KW)})
    if TEST:
        cts = ["Hofbauer cell"]
    print("myeloid cell-type labels:", len(cts), cts, flush=True)
    if not cts:
        raise SystemExit("no myeloid labels found in summary_cell_counts")
    obs = exp.obs.read(value_filter=f"is_primary_data == True and cell_type in {cts}", column_names=COLS).concat().to_pandas()
    print(f"obs rows: {len(obs)}", flush=True)
    obs = obs[obs.assay.astype(str).str.startswith("10x").to_numpy()].sort_values("soma_joinid").reset_index(drop=True)
    print("10x cells:", len(obs), flush=True)
    rng = np.random.default_rng(SEED)
    obs["r"] = rng.random(len(obs))
    obs = obs.sort_values(["r"])
    obs["rank"] = obs.groupby(KEY, observed=True).cumcount()
    sub = obs[obs["rank"] < (100 if TEST else CAP)].drop(columns=["r", "rank"]).sort_values("soma_joinid")
    sub = sub.reset_index(drop=True)
    for c in COLS[1:-1]:
        sub[c] = sub[c].astype(str)
    print("kept cells:", len(sub), "groups:", sub.groupby(KEY).ngroups, flush=True)
    var = exp.ms["RNA"].var.read(column_names=["soma_joinid", "feature_id", "feature_name", "feature_length"]).concat().to_pandas()
    var = var[var.feature_name.isin(GENES)].copy()
    missing = sorted(set(GENES) - set(var.feature_name))
    if missing:
        raise SystemExit(f"genes missing from Census var: {missing}")
    var["order"] = var.feature_name.map({g: i for i, g in enumerate(GENES)})
    var = var.sort_values("order").drop(columns=["order"]).reset_index(drop=True)
    return sub, var


def _init():
    global _CENSUS, _X
    import cellxgene_census
    ctx = cellxgene_census.get_default_soma_context(tiledb_config={"soma.init_buffer_bytes": BUF,
                                                                   "py.init_buffer_bytes": BUF})
    _CENSUS = cellxgene_census.open_soma(census_version=CENSUS_VERSION, context=ctx)
    _X = _CENSUS["census_data"]["homo_sapiens"].ms["RNA"].X["raw"]


def read_part(task):
    """Read raw counts of one part (sorted soma_joinids x genes) and write it to its part file."""
    path, ids, vid = task
    t0 = time.time()
    tbl = _X.read((ids, vid)).tables().concat()
    cj = tbl["soma_dim_0"].to_numpy()
    rows = np.searchsorted(ids, cj)
    if len(cj) and not np.array_equal(ids[np.minimum(rows, len(ids) - 1)], cj):
        raise RuntimeError("joinid mapping failed")
    col_of = {int(v): i for i, v in enumerate(vid)}
    cols = np.array([col_of[int(v)] for v in tbl["soma_dim_1"].to_numpy()], dtype=np.int64)
    m = sp.csr_matrix((tbl["soma_data"].to_numpy().astype(np.float32), (rows, cols)), shape=(len(ids), len(vid)))
    tmp = path.replace(".npz", f".tmp{os.getpid()}.npz")
    sp.save_npz(tmp, m)
    os.replace(tmp, path)
    return path, m.nnz, time.time() - t0


def n_parts_of(c, n_cells):
    return (min(CH, n_cells - c * CH) + SUB - 1) // SUB


def assemble(c, n_parts):
    fin = os.path.join(OD, f"chunk_{c:04d}.npz")
    parts = [os.path.join(OD, f"part_{c:04d}_{s:02d}.npz") for s in range(n_parts)]
    if os.path.exists(fin) or not all(os.path.exists(p) for p in parts):
        return False
    m = sp.vstack([sp.load_npz(p) for p in parts]).tocsr()
    tmp = fin.replace(".npz", f".tmp{os.getpid()}.npz")
    sp.save_npz(tmp, m)
    os.replace(tmp, fin)
    for p in parts:
        os.remove(p)
    return True


def main():
    import cellxgene_census
    os.makedirs(OD, exist_ok=True)
    t0 = time.time()
    with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
        print(census["census_info"]["summary"].read().concat().to_pandas().to_string(), flush=True)
        sub, var = choose_cells(census)
    var.to_csv(os.path.join(OD, "genes.tsv"), sep="\t", index=False)
    sub.to_csv(os.path.join(OD, "cells.tsv.gz"), sep="\t", index=False)
    jid = sub.soma_joinid.to_numpy()
    vid = var.soma_joinid.to_numpy()
    nch = (len(jid) + CH - 1) // CH
    tasks = []
    for c in reversed(range(nch)):      # last chunks first
        fin = os.path.join(OD, f"chunk_{c:04d}.npz")
        if os.path.exists(fin):
            n_rows = sp.load_npz(fin).shape[0]   # a file cut short by an interrupted run fails here
            if n_rows != len(jid[c * CH:(c + 1) * CH]):
                raise RuntimeError(f"{fin} has {n_rows} rows; delete it and rerun")
            continue
        ids_c = jid[c * CH:(c + 1) * CH]
        for s in range(n_parts_of(c, len(jid))):
            path = os.path.join(OD, f"part_{c:04d}_{s:02d}.npz")
            if not os.path.exists(path):
                tasks.append((path, ids_c[s * SUB:(s + 1) * SUB], vid))
    nw = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    print(f"{nch} chunks, {len(tasks)} parts to read with {nw} workers ({time.time() - t0:.0f} s)", flush=True)
    if tasks:
        with ProcessPoolExecutor(nw, mp_context=mp.get_context("spawn"), initializer=_init) as pool:
            futs = [pool.submit(read_part, t) for t in tasks]
            for k, fut in enumerate(as_completed(futs), 1):
                path, nnz, dt = fut.result()   # a dead worker raises BrokenProcessPool here
                print(f"part {k}/{len(tasks)} {os.path.basename(path)}: {nnz} nonzero, {dt:.0f} s "
                      f"({time.time() - t0:.0f} s)", flush=True)
                c = int(os.path.basename(path)[5:9])
                assemble(c, n_parts_of(c, len(jid)))
    for c in range(nch):
        assemble(c, n_parts_of(c, len(jid)))
    have = sorted(f for f in os.listdir(OD) if re.fullmatch(r"chunk_\d{4}\.npz", f))
    if len(have) != nch:
        raise RuntimeError(f"{len(have)} of {nch} chunks present")
    if not MERGE:
        print(f"all {nch} chunk files present; not merging ({time.time() - t0:.0f} s)", flush=True)
        return
    M = sp.vstack([sp.load_npz(os.path.join(OD, f)) for f in have]).tocsr()
    if M.shape[0] != len(jid):
        raise RuntimeError("row count mismatch")
    if M.nnz == 0:
        raise RuntimeError("no counts returned")
    tmp = os.path.join(OD, "counts.tmp.npz")
    sp.save_npz(tmp, M)
    os.replace(tmp, os.path.join(OD, "counts.npz"))
    with open(os.path.join(OD, "DONE"), "w") as f:
        f.write(f"{CENSUS_VERSION}\tcells={len(jid)}\tgenes={len(vid)}\tcap={100 if TEST else CAP}\tseed={SEED}\n")
    for f in have:
        os.remove(os.path.join(OD, f))
    print(f"DONE {len(jid)} cells x {len(vid)} genes, {M.nnz} nonzero ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
