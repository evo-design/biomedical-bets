"""Per-donor pseudobulk of mature oligodendrocytes (MOL clusters) from the Allen Institute mouse aging atlas
(Zeng-Aging-Mouse-10Xv3, ABC atlas release 20241130), unbiased libraries only.

Usage: 00_pb_allen.py <allen_dir>
Reads <allen_dir>/Zeng-Aging-Mouse-10Xv3-raw.h5ad, cell_metadata.csv and cluster.csv; writes
<allen_dir>/pb/donor_MOL_counts.npy, donor_MOL_meta.tsv and genes.tsv. Called by fetch_data.sh only when missing."""
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

A = Path(sys.argv[1])
OUT = A / "pb"
OUT.mkdir(exist_ok=True)


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a], dtype=object)


cm = pd.read_csv(A / "cell_metadata.csv", dtype={"cell_label": str})
cl = pd.read_csv(A / "cluster.csv")
cm = cm.merge(cl[["cluster_alias", "cluster_name"]], on="cluster_alias", how="left")
cm = cm[cm.cluster_name.str.contains("_MOL NN", na=False) & cm.population_sampling.eq("unbiased")]
print("unbiased MOL cells", len(cm), "donors", cm.donor_label.nunique(), flush=True)
with h5py.File(A / "Zeng-Aging-Mouse-10Xv3-raw.h5ad", "r") as f:
    obs = f["obs"]
    k = obs.attrs.get("_index", "_index")
    k = k.decode() if isinstance(k, bytes) else k
    idx = dec(obs[k][:])
    var = f["var"]
    kv = var.attrs.get("_index", "_index")
    kv = kv.decode() if isinstance(kv, bytes) else kv
    vid = dec(var[kv][:])
    o = var["gene_symbol"]
    sym = dec(o[:] if not isinstance(o, h5py.Group) else o["categories"][:][o["codes"][:]])
    X = f["X"]
    enc = X.attrs.get("encoding-type", b"")
    enc = enc.decode() if isinstance(enc, bytes) else enc
    if enc != "csr_matrix":
        raise RuntimeError("X is not CSR")
    ng = int(X.attrs["shape"][1])
    indptr = X["indptr"][:]
    m = cm.set_index("cell_label")
    pos = pd.Index(idx).get_indexer(m.index)
    print("cells matched to h5ad:", int((pos >= 0).sum()), "of", len(m), flush=True)
    if (pos < 0).any():
        raise RuntimeError("metadata cells missing from the h5ad")
    m["row"] = pos
    keys = sorted(m.donor_label.unique())
    kmap = dict(zip(keys, range(len(keys))))
    rowgrp = pd.Series(m.donor_label.map(kmap).values, index=m.row.values)
    acc = np.zeros((len(keys), ng), dtype=np.float64)
    rows = np.sort(m.row.values)
    lo, hi = rows.min(), rows.max() + 1
    B, t0, checked = 50000, time.time(), False
    for s0 in range(lo, hi, B):
        e0 = min(s0 + B, hi)
        r = rows[(rows >= s0) & (rows < e0)]
        if len(r) == 0:
            continue
        a, b = indptr[s0], indptr[e0]
        M = sp.csr_matrix((X["data"][a:b], X["indices"][a:b], indptr[s0:e0 + 1] - a), shape=(e0 - s0, ng))
        if not checked:
            if not np.all(np.abs(M.data[:100000] - np.round(M.data[:100000])) < 1e-6):
                raise RuntimeError("X does not look like raw counts")
            checked = True
        Agg = sp.csr_matrix((np.ones(len(r)), (rowgrp.loc[r].values, r - s0)), shape=(len(keys), e0 - s0))
        acc += (Agg @ M).toarray()
        print(f"rows {e0}/{hi} {time.time() - t0:.0f}s", flush=True)
meta = (m.groupby("donor_label").agg(age=("donor_age_category", "first"), sex=("donor_sex", "first"),
                                     n_cells=("row", "size")).reindex(keys))
meta.index.name = "donor"
np.save(OUT / "donor_MOL_counts.npy", acc.astype(np.float32))
meta.to_csv(OUT / "donor_MOL_meta.tsv", sep="\t")
pd.DataFrame({"gene_id": vid, "symbol": sym}).to_csv(OUT / "genes.tsv", sep="\t", index=False)
print("saved", acc.shape)
