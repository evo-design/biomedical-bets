"""Extract per-cell raw counts of a few genes, total counts, and donor metadata from the Human Breast Cell Atlas
single-cell data (Kumar et al. 2023; CZ CELLxGENE, "scRNA-seq data - all cells", 714,331 cells).

    python3 analysis/fmo3-age-rise/04_breast_extract.py      # about 7 GB read; run inside the SLURM job

Reads the raw count matrix (raw/X, CSR) in blocks with h5py and writes DATA/fmo3-age-rise/work/hbca_cells.parquet.
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SRC = DATA / "fmo3-age-rise" / "dl" / "cxg" / "hbca_842c6f5d-4a94-4eef-8510-8c792d1124bc.h5ad"
OUT = DATA / "fmo3-age-rise" / "work" / "hbca_cells.parquet"
OUT.parent.mkdir(parents=True, exist_ok=True)
GENES = ["FMO1", "FMO2", "FMO3", "FMO4", "FMO5"]
FIELDS = ["donor_id", "author_cell_type", "age_group", "procedure_group", "disease", "sample_source",
          "donor_menopausal_status", "suspension_dissociation_time"]


def get(x):
    if isinstance(x, h5py.Group):
        return pd.Categorical.from_codes(x["codes"][:], x["categories"].asstr()[:])
    return x.asstr()[:] if x.dtype.kind == "O" else x[:]


with h5py.File(SRC, "r") as f:
    obs = pd.DataFrame({k: get(f["obs/" + k]) for k in FIELDS})
    m = f["raw/X"]
    assert m.attrs["encoding-type"] == "csr_matrix"
    n, G = (int(v) for v in m.attrs["shape"])
    names = np.asarray(get(f["raw/var"]["feature_name"])).astype(str)
    idx = np.array([np.flatnonzero(names == g)[0] for g in GENES])
    indptr = m["indptr"][:]
    ct, tot = np.zeros((n, len(idx)), np.int32), np.zeros(n, np.float64)
    step = 20000
    for j in range(0, n, step):
        e = min(n, j + step)
        a, b = indptr[j], indptr[e]
        v, ind = m["data"][a:b], m["indices"][a:b]
        assert np.all(v >= 0) and np.all(np.rint(v) == v), "raw/X is not integer counts"
        x = sp.csr_matrix((v, ind, indptr[j:e + 1] - a), shape=(e - j, G))
        ct[j:e] = x[:, idx].toarray()
        tot[j:e] = np.ravel(x.sum(1))
obs["umi"] = tot
for i, g in enumerate(GENES):
    obs[g] = ct[:, i]
for c in FIELDS:
    obs[c] = obs[c].astype(str)
obs.to_parquet(OUT, index=False)
print("cells", n, "FMO3 counts", int(obs.FMO3.sum()), "total counts", int(obs.umi.sum()), flush=True)
