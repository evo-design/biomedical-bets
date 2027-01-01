#!/usr/bin/env python3
"""Genome-wide scan: per-window astrocyte and peripheral statistics for every atlas window.

Streams the whole count matrix (about 167 GB, row-major) in blocks of rows and, for each window, computes CPM
statistics over the population groups defined in groups.py:
  med_big, med_other   median CPM over healthy astrocyte populations of the largest brain study / of the other studies
  periph_max, periph_p995, periph_median, periph_n_on
                       over deep healthy peripheral populations (>= 2 million insertions); n_on counts CPM >= 2
  liver_max            over deep healthy liver populations
  brain_p95            95th percentile over deep healthy non-astrocyte brain populations
Writes $BB_DATA/slc7a11-astrocyte-element/scan_stats.npz (one row per atlas window, float32). Runs through SLURM
(03_scan.sbatch, 4 worker processes): about 6 minutes; 32 GB is requested because memory-mapped pages
count toward the job's memory (16.8 GB peak in our run). `--rows a:b` scans a slice (for testing).
"""
import argparse
import multiprocessing as mp
import time

import numpy as np

import groups as G

STATS = ["med_big", "med_other", "periph_max", "periph_p995", "periph_median", "periph_n_on", "liver_max",
         "brain_p95"]


def scan_range(r0, r1, job):
    """Statistics for rows r0..r1 (one worker)."""
    M = np.load(G.ATLAS_V2 / "matrix.npy", mmap_mode="r")
    allc, scale, sl, block = job["allc"], job["scale"], job["sl"], job["block"]
    out = np.zeros((r1 - r0, len(STATS)), dtype=np.float32)
    t0 = time.time()
    for s in range(r0, r1, block):
        e = min(s + block, r1)
        blk = np.array(M[s:e, :])                      # contiguous read of whole rows
        C = blk[:, allc].astype(np.float64) * scale[None, :]
        P = C[:, sl["periph"]]
        o = out[s - r0:e - r0]
        o[:, 0] = np.median(C[:, sl["big"]], axis=1)
        o[:, 1] = np.median(C[:, sl["other"]], axis=1)
        o[:, 2] = P.max(axis=1)
        o[:, 3] = np.percentile(P, 99.5, axis=1)
        o[:, 4] = np.median(P, axis=1)
        o[:, 5] = (P >= G.ON).sum(axis=1)
        o[:, 6] = C[:, sl["liver"]].max(axis=1)
        o[:, 7] = np.percentile(C[:, sl["brain"]], 95, axis=1)
        if ((s - r0) // block) % 25 == 0:
            print(f"rows {s}-{e} of {r0}-{r1}, {time.time() - t0:.0f} s", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", default="", help="a:b to scan a slice of rows")
    ap.add_argument("--out", default=str(G.WORK / "scan_stats.npz"))
    ap.add_argument("--block", type=int, default=8000)
    ap.add_argument("--workers", type=int, default=1, help="processes reading separate row ranges")
    a = ap.parse_args()
    obs = G.load_obs()
    lab = G.group_labels(obs)
    m = G.masks(obs)
    ins = np.maximum(obs["insertions"].astype(float).values, 1.0)
    M = np.load(G.ATLAS_V2 / "matrix.npy", mmap_mode="r")
    if M.shape[1] != len(obs):
        raise SystemExit("matrix columns do not match observations")
    cols = {
        "big": np.where(lab == "astro_healthy_big")[0],
        "other": np.where(lab == "astro_healthy_other")[0],
        "periph": np.where(m["periph"] & m["deep"])[0],
        "liver": np.where(m["liver"] & m["deep"])[0],
        "brain": np.where((lab == "brain_other_healthy") & m["deep"])[0],
    }
    print({k: len(v) for k, v in cols.items()}, flush=True)
    allc = np.concatenate(list(cols.values()))
    scale = (1e6 / ins[allc]).astype(np.float64)
    off = np.cumsum([0] + [len(v) for v in cols.values()])
    sl = {k: slice(off[i], off[i + 1]) for i, k in enumerate(cols)}
    r0, r1 = (0, M.shape[0]) if not a.rows else map(int, a.rows.split(":"))
    edges = np.linspace(r0, r1, a.workers + 1).astype(int)
    job = dict(allc=allc, scale=scale, sl=sl, block=a.block)
    t0 = time.time()
    with mp.get_context("fork").Pool(a.workers) as pool:
        parts = pool.starmap(scan_range, [(int(edges[i]), int(edges[i + 1]), job) for i in range(a.workers)])
    out = np.concatenate(parts, axis=0)
    G.WORK.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out, stats=out, names=np.array(STATS), rows=np.arange(r0, r1),
                        n_cols=np.array([len(cols[k]) for k in cols]))
    print(f"wrote {a.out}: {out.shape}, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
