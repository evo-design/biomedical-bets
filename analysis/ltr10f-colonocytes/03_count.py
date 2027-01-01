"""Count Tn5 insertions per labelled cell and per cell group, for one or more libraries (step 03).

Usage: 03_count.py DATASET N_WORKERS SHARD N_SHARDS
Each fragment contributes two insertions, at start and at end - 1 (fragment files use 0-based starts).
Only fragments of labelled cells on chr1-22 and chrX are used.

For each library writes DATA/ltr10f-colonocytes/counts/<dataset>/<library>.npz with
  cells:      barcode, group index, and per-cell counts (fragments, insertions, short fragments < 147 bp, and
              insertions in each merged set of regions/sets.npz)
  per group:  insertions in every LTR copy, in every per-copy flank window, in every shuffled interval, in every gene
              promoter window, in 1-Mb genome bins, and a fragment-length histogram (0 to 1000 bp, last bin 1000+).
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.csv as pcsv

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DATASET, NW, SHARD, NSHARD = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
if os.environ.get("SLURM_MEM_PER_NODE"):  # at most one worker per 20 GB of job memory (8 workers on 3-GB files peaked at 126 GB)
    NW = max(1, min(NW, int(os.environ["SLURM_MEM_PER_NODE"]) // 20480))
BASE = DATA / "ltr10f-colonocytes"
REG = BASE / "regions"
OUT = BASE / "counts" / DATASET
OUT.mkdir(parents=True, exist_ok=True)
FRAGDIR = {"becker": BASE / "dl/gse201336", "gse273194": BASE / "dl/gse273194", "gse184462": BASE / "dl/gse184462",
           "tcga": BASE / "dl/tcga_coad"}[DATASET]
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
CIDX = {c: i for i, c in enumerate(CHROMS)}
BIN = 1_000_000
MAXLEN = 1000

SETS = ["ap1", "prom", "tss_core", "tss_flank", "blacklist", "LTR10F", "LTR10A", "flank_LTR10F", "flank_LTR10A"]
_npz = np.load(REG / "sets.npz")
MSETS = {k: {c: (_npz[f"{k}|{c}|s"], _npz[f"{k}|{c}|e"]) for c in CHROMS} for k in SETS}


def by_chrom(df):
    """Interval table -> {chrom: (row indices, starts, ends)}; intervals may overlap."""
    d = {}
    ch = df.chrom.to_numpy()
    s = df.start.to_numpy(np.int64)
    e = df.end.to_numpy(np.int64)
    for c in CHROMS:
        i = np.flatnonzero(ch == c)
        d[c] = (i, s[i], e[i])
    return d


IV = {
    "ltr": by_chrom(pd.read_csv(REG / "ltr_copies.tsv.gz", sep="\t", usecols=["chrom", "start", "end"])),
    "flankwin": by_chrom(pd.read_csv(REG / "flank_windows.tsv.gz", sep="\t", usecols=["chrom", "start", "end"])),
    "shuf": by_chrom(pd.read_csv(REG / "shuffles.tsv.gz", sep="\t", usecols=["chrom", "start", "end"])),
    "promgene": by_chrom(pd.read_csv(REG / "promoters_gene.tsv.gz", sep="\t", usecols=["chrom", "start", "end"])),
}
NIV = {k: sum(len(v[c][0]) for c in CHROMS) for k, v in IV.items()}
FAI = pd.read_csv(PUBLIC / "hg38/hg38.fa.fai", sep="\t", header=None, index_col=0)
NB = {c: int(FAI.loc[c, 1] // BIN + 1) for c in CHROMS}
BOFF = dict(zip(CHROMS, np.concatenate([[0], np.cumsum([NB[c] for c in CHROMS])[:-1]])))
NBIN = int(sum(NB.values()))

LAB = pd.read_csv(BASE / "labels" / f"{DATASET}.tsv.gz", sep="\t")


def inside(p, iv):
    s, e = iv
    if len(s) == 0:
        return np.zeros(len(p), bool)
    i = np.searchsorted(s, p, side="right") - 1
    ok = i >= 0
    ok[ok] = p[ok] < e[i[ok]]
    return ok


def n_header(path):
    """Number of leading '#' lines and number of tab-separated columns of the first data line."""
    import gzip
    n = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] != "#":
                return n, line.rstrip("\n").count("\t") + 1
            n += 1
    raise SystemExit(f"{path}: no data lines")


def process(lib):
    out = OUT / f"{lib}.npz"
    if out.exists():
        return lib, "cached"
    path = FRAGDIR / lib
    if not path.exists():
        hits = [h for h in FRAGDIR.rglob(lib) if h.is_file()]  # the TCGA archive nests each file in a same-named directory
        if len(hits) != 1:
            raise FileNotFoundError(f"{lib}: {len(hits)} matches under {FRAGDIR}")
        path = hits[0]
    lab = LAB[LAB.library == lib].reset_index(drop=True)
    if lab.barcode.duplicated().any():
        raise SystemExit(f"{lib}: duplicated barcodes in labels")
    groups = sorted(lab.group.unique())
    gidx = {g: i for i, g in enumerate(groups)}
    cell_g = lab.group.map(gidx).to_numpy(np.int64)
    bc_index = pd.Index(lab.barcode.to_numpy())
    nc, ng = len(lab), len(groups)
    pc = {k: np.zeros(nc, np.int64) for k in ["n_frag", "n_ins", "n_short"] + SETS}
    pg = {k: np.zeros((ng, n), np.int64) for k, n in NIV.items()}
    pg["bins"] = np.zeros((ng, NBIN), np.int64)
    pg["fraglen"] = np.zeros((ng, MAXLEN + 1), np.int64)
    nskip, ncol = n_header(path)
    names = ["chrom", "start", "end", "bc"] + [f"x{i}" for i in range(ncol - 4)]
    # single-threaded decoding: many workers share a node, and pyarrow's default thread pool reads blocks ahead
    ropt = pcsv.ReadOptions(column_names=names, skip_rows=nskip, block_size=1 << 27, use_threads=False)
    popt = pcsv.ParseOptions(delimiter="\t")
    copt = pcsv.ConvertOptions(include_columns=["chrom", "start", "end", "bc"],
                               column_types={"chrom": pa.dictionary(pa.int32(), pa.string()), "start": pa.int64(),
                                             "end": pa.int64(), "bc": pa.dictionary(pa.int32(), pa.string())})
    n_all = 0
    with pcsv.open_csv(path, read_options=ropt, parse_options=popt, convert_options=copt) as reader:
        for batch in reader:
            n_all += batch.num_rows
            ch = batch.column(0)
            bc = batch.column(3)
            cmap = np.array([CIDX.get(x, -1) for x in ch.dictionary.to_pylist()], np.int64)
            bmap = bc_index.get_indexer(bc.dictionary.to_numpy(zero_copy_only=False)).astype(np.int64)
            ci = cmap[ch.indices.to_numpy()]
            cell = bmap[bc.indices.to_numpy()]
            keep = (ci >= 0) & (cell >= 0)
            if not keep.any():
                continue
            ci, cell = ci[keep], cell[keep]
            st = batch.column(1).to_numpy()[keep]
            en = batch.column(2).to_numpy()[keep]
            flen = en - st
            pc["n_frag"] += np.bincount(cell, minlength=nc)
            pc["n_short"] += np.bincount(cell[flen < 147], minlength=nc)
            g = cell_g[cell]
            pg["fraglen"] += np.bincount(g * (MAXLEN + 1) + np.minimum(flen, MAXLEN),
                                         minlength=ng * (MAXLEN + 1)).reshape(ng, MAXLEN + 1)
            pos = np.concatenate([st, en - 1])
            pcell = np.concatenate([cell, cell])
            pch = np.concatenate([ci, ci])
            pc["n_ins"] += np.bincount(pcell, minlength=nc)
            pgrp = cell_g[pcell]
            for c_i, c in enumerate(CHROMS):
                m = pch == c_i
                if not m.any():
                    continue
                p = pos[m]
                pcl = pcell[m]
                pgg = pgrp[m]
                b = BOFF[c] + p // BIN
                pg["bins"] += np.bincount(pgg * NBIN + b, minlength=ng * NBIN).reshape(ng, NBIN)
                for k in SETS:
                    ok = inside(p, MSETS[k][c])
                    if ok.any():
                        pc[k] += np.bincount(pcl[ok], minlength=nc)
                order = np.argsort(pgg * (1 << 32) + p, kind="stable")
                ps, gs = p[order], pgg[order]
                bounds = np.searchsorted(gs, np.arange(ng + 1))
                for gi in range(ng):
                    sl = ps[bounds[gi]:bounds[gi + 1]]
                    if len(sl) == 0:
                        continue
                    for k, ivd in IV.items():
                        idx, s0, e0 = ivd[c]
                        if len(idx) == 0:
                            continue
                        pg[k][gi, idx] += np.searchsorted(sl, e0, "left") - np.searchsorted(sl, s0, "left")
    if pc["n_frag"].sum() == 0:
        raise SystemExit(f"{lib}: no fragments matched labelled barcodes (labels {nc})")
    matched = int((pc["n_frag"] > 0).sum())
    if matched < 0.9 * nc:
        print(f"WARNING {lib}: only {matched} of {nc} labelled cells have fragments", flush=True)
    tmp = out.parent / f"{out.name}.{os.getpid()}.tmp.npz"  # unique per process; renamed atomically
    np.savez_compressed(tmp, barcode=lab.barcode.to_numpy().astype(str),
                        cell_group=cell_g, groups=np.array(groups), **{f"c_{k}": v for k, v in pc.items()},
                        **{f"g_{k}": v.astype(np.int32) for k, v in pg.items()},
                        meta=json.dumps({"n_fragments_file": n_all, "n_cells": nc, "n_cells_matched": matched}))
    tmp.rename(out)
    return lib, f"cells {nc} matched {matched} frags {int(pc['n_frag'].sum())}"


if __name__ == "__main__":
    libs = sorted(LAB.library.unique())
    mine = libs[SHARD::NSHARD]
    print(DATASET, "libraries", len(libs), "this shard", len(mine), flush=True)
    # a worker killed by the kernel (out of memory) raises BrokenProcessPool here instead of hanging
    with ProcessPoolExecutor(NW) as ex:
        futs = [ex.submit(process, lib) for lib in mine]
        for f in as_completed(futs):
            lib, msg = f.result()
            print(lib, msg, flush=True)
    print("done", flush=True)
