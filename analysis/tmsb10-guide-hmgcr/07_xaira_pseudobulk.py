"""HCT116 X-Atlas/Orion genome-wide Perturb-seq (Hugging Face Xaira-Therapeutics/X-Atlas-Orion, 109 parquet files):
summed UMIs per perturbation (guide pair) for all genes, and per-cell rows for the focus perturbations and a random
10% of non-targeting cells (seed 20261224). Only cells passing the dataset's guide filter are used.

Outputs (DATA/tmsb10-guide-hmgcr/work/): xaira_pb.npy (float32, perturbations x genes), xaira_pert.tsv, xaira_genes.tsv,
xaira_focal.npz (CSR cells x genes), xaira_focal_obs.tsv
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.sparse as sp

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

XD = DATA / "tmsb10-guide-hmgcr" / "dl" / "xaira"
WORK = DATA / "tmsb10-guide-hmgcr" / "work"
WORK.mkdir(parents=True, exist_ok=True)
G = pd.read_parquet(XD / "gene_metadata.parquet").sort_values("gene_token_id")
NG = int(G.gene_token_id.max()) + 1
assert NG == len(G), (NG, len(G))
FOCAL = {"TMSB10", "TLK1", "AAR2", "TMEM129", "KIAA2013", "HMGCR"}
rng = np.random.default_rng(20261224)
files = [XD / f"HCT116_Batch{i}.parquet" for i in range(1, 110)]
missing = [f for f in files if not f.exists()]
if missing:
    raise SystemExit(f"missing {len(missing)} HCT116 files, e.g. {missing[0]}")
pidx, pgene = {}, {}
PMAX = 25000
pb = np.zeros((PMAX, NG), dtype=np.float32)
ncell = np.zeros(PMAX, dtype=np.int64)
tot = np.zeros(PMAX, dtype=np.float64)
focal_mats, focal_obs = [], []
t0 = time.time()
for fi, f in enumerate(files):
    t = pq.read_table(f)
    keep = np.asarray(t.column("pass_guide_filter").to_numpy()) == 1
    meta = t.select(["guide_target", "gene_target", "total_counts", "cell_barcode"]).to_pandas()
    tok = t.column("gene_token_id").combine_chunks()
    val = t.column("gene_expression").combine_chunks()
    offs = tok.offsets.to_numpy()
    assert np.array_equal(offs, val.offsets.to_numpy())
    X = sp.csr_matrix((val.values.to_numpy().astype(np.float32), tok.values.to_numpy().astype(np.int32), offs),
                      shape=(len(meta), NG))
    del t, tok, val
    X = X[keep]
    meta = meta[keep].reset_index(drop=True)
    rs = np.asarray(X.sum(axis=1)).ravel()
    bad = np.abs(rs - meta.total_counts.values) > 0.5
    if bad.any():
        print(f"WARNING {f.name}: {int(bad.sum())} cells with row sum != total_counts", flush=True)
    ids = np.empty(len(meta), dtype=np.int64)
    for i, (g, gt) in enumerate(zip(meta.guide_target.values, meta.gene_target.values)):
        j = pidx.get(g)
        if j is None:
            j = len(pidx)
            pidx[g], pgene[g] = j, gt
            if j >= PMAX:
                raise SystemExit("PMAX exceeded")
        ids[i] = j
    u, inv = np.unique(ids, return_inverse=True)
    M = sp.csr_matrix((np.ones(len(ids), dtype=np.float32), (inv, np.arange(len(ids)))), shape=(len(u), len(ids)))
    pb[u] += (M @ X).toarray()
    np.add.at(ncell, ids, 1)
    np.add.at(tot, ids, rs)
    isntc = meta.gene_target.values == "Non-Targeting"
    sel = np.isin(meta.gene_target.values, list(FOCAL)) | (isntc & (rng.random(len(meta)) < 0.10))
    if sel.any():
        focal_mats.append(X[sel])
        m = meta[sel].copy()
        m["row_sum"] = rs[sel]
        m["file"] = f.name
        focal_obs.append(m)
    print(f"{fi + 1}/109 {f.name} cells {len(meta)} perturbations {len(pidx)} t={time.time() - t0:.0f}s", flush=True)
P = len(pidx)
names = sorted(pidx, key=pidx.get)
np.save(WORK / "xaira_pb.npy", pb[:P])
pd.DataFrame({"perturbation": names, "gene_target": [pgene[n] for n in names], "n_cells": ncell[:P],
              "total_umis": tot[:P]}).to_csv(WORK / "xaira_pert.tsv", sep="\t", index=False)
G.to_csv(WORK / "xaira_genes.tsv", sep="\t", index=False)
sp.save_npz(WORK / "xaira_focal.npz", sp.vstack(focal_mats).tocsr())
pd.concat(focal_obs).to_csv(WORK / "xaira_focal_obs.tsv", sep="\t", index=False)
print("done", P, "perturbations", flush=True)
