"""Read raw counts of selected genes and per-cell totals from the three CELLxGENE files.

    python3 01_extract_cxg.py t2d48|hpap|mouse_atlas

Writes results/cxg_<name>_percell.tsv.gz: one row per kept cell with its metadata, total raw counts (all genes), and
raw counts of the genes below. Counts come from raw/X and are checked to be integers.
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
OUT = A / "results"
OUT.mkdir(exist_ok=True)
DL = DATA / "kv7-openers-insulin" / "dl" / "cxg"

# Kv7 subunits (KCNQ1-5), the beta-cell KATP channel (KCNJ11, ABCC8) as a positive control, and hormone genes.
HUMAN = ["KCNQ1", "KCNQ2", "KCNQ3", "KCNQ4", "KCNQ5", "KCNJ11", "ABCC8", "INS", "GCG", "SST"]
MOUSE = ["Kcnq1", "Kcnq2", "Kcnq3", "Kcnq4", "Kcnq5", "Kcnj11", "Abcc8", "Ins1", "Gcg", "Sst"]
ENDOCRINE_HPAP = ["pancreatic A cell", "type B pancreatic cell", "pancreatic D cell"]
FILES = {
    "t2d48": ("t2d48_beta_faacd98e-af54-459d-8a7a-74427766bc81.h5ad", ["donor_id", "disease"], HUMAN),
    "hpap": ("hpap_b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad", ["donor_id", "disease_state", "cell_type"], HUMAN),
    "mouse_atlas": ("mouse_islet_atlas_2cf0b367-e31b-4ab3-8557-8f2c4ac2a31a.h5ad",
                    ["dataset", "dataset__design__sample", "disease", "cell_type_reannotatedIntegrated", "low_q"], MOUSE),
}
# Mouse atlas: adult islets of untreated or control animals (the atlas's "normal" cells of the 4-month, aged, NOD
# time-course, db/db, and multiple-low-dose streptozotocin studies), alpha, beta, and delta cells, low-quality cells
# excluded.
MOUSE_DATASETS = ["4m", "aged", "8-16wNOD", "db/db", "mSTZ"]


def obscol(f, k):
    o = f["obs"][k]
    if isinstance(o, h5py.Group):
        cats = o["categories"].asstr()[:] if o["categories"].dtype.kind == "O" else o["categories"][:]
        codes = o["codes"][:]
        return np.where(codes < 0, "NA", np.asarray(cats, dtype=object)[np.maximum(codes, 0)])
    v = o[:]
    return v.astype(str) if v.dtype.kind in "SO" else v


def main(name):
    fname, cols, genes = FILES[name]
    f = h5py.File(DL / fname, "r")
    fn = f["raw/var"]["feature_name"]
    sym = (np.asarray(fn["categories"].asstr()[:], dtype=object)[fn["codes"][:]] if isinstance(fn, h5py.Group)
           else fn.asstr()[:])
    obs = pd.DataFrame({k: obscol(f, k) for k in cols})
    if name == "mouse_atlas":
        keep = (obs["disease"].eq("normal") & obs["dataset"].isin(MOUSE_DATASETS)
                & obs["cell_type_reannotatedIntegrated"].isin(["alpha", "beta", "delta"]) & ~obs["low_q"].astype(bool))
    elif name == "hpap":
        keep = obs["cell_type"].isin(ENDOCRINE_HPAP)
    else:
        keep = pd.Series(True, index=obs.index)
    keep = keep.to_numpy()
    if not keep.any():
        raise SystemExit(f"{name}: no cells kept")
    gidx = []
    for g in genes:
        w = np.flatnonzero(sym == g)
        if len(w) != 1:
            raise SystemExit(f"{name}: gene {g} matches {len(w)} features")
        gidx.append(int(w[0]))
    X = f["raw/X"]
    indptr = X["indptr"][:].astype(np.int64)
    n, G = len(indptr) - 1, len(sym)
    if n != len(obs):
        raise SystemExit(f"{name}: {n} rows in raw/X but {len(obs)} cells in obs")
    tot = np.zeros(n)
    sel = np.zeros((n, len(genes)))
    step = 20000
    for i in range(0, n, step):
        e = min(n, i + step)
        s0, s1 = indptr[i], indptr[e]
        data = X["data"][s0:s1]
        if not np.allclose(data, np.round(data)):
            raise SystemExit(f"{name}: raw/X holds non-integer values")
        M = csr_matrix((data.astype(np.float64), X["indices"][s0:s1], indptr[i:e + 1] - s0), shape=(e - i, G))
        tot[i:e] = np.asarray(M.sum(1)).ravel()
        sel[i:e] = M[:, gidx].toarray()
        print(name, e, n, flush=True)
    pc = obs.copy()
    for j, g in enumerate(genes):
        pc[g] = sel[:, j].astype(np.int64)
    pc["total"] = tot.astype(np.int64)
    pc = pc[keep].reset_index(drop=True)
    if name == "mouse_atlas":
        pc = pc.drop(columns=["low_q"])
    pc.to_csv(OUT / f"cxg_{name}_percell.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    print(name, "kept cells", len(pc), "of", n, flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
