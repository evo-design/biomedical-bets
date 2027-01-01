"""Per-cell counts of FMO3 and a few marker genes, with total counts, from one adipose single-nucleus file.

    python3 analysis/fmo3-visceral-precursors/01_extract.py <emont|laz_visceral|laz_subcutaneous>

Raw integer counts are read in row chunks from the file's raw count matrix (CSR). Genes are matched by symbol
(feature_name). Donor IDs are replaced by D01, D02, ... within each file. Writes
DATA/fmo3-visceral-precursors/work/cells_<name>.tsv.gz.
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "fmo3-visceral-precursors" / "dl" / "cxg"
WORK = DATA / "fmo3-visceral-precursors" / "work"
WORK.mkdir(parents=True, exist_ok=True)
FILES = {"emont": "emont2022_dba721a5-b215-450a-bda5-0ad3ff5f9665.h5ad",
         "laz_visceral": "lazarescu_visceral_8fbbfb62-cc22-442c-86f6-6e0da6ce16d0.h5ad",
         "laz_subcutaneous": "lazarescu_subcutaneous_74a0cfc9-5b5d-4fdc-81aa-eb41141a8592.h5ad"}
GENES = ["FMO3", "ADIPOQ", "PLIN1", "PDGFRA", "DCN", "MSLN"]
OBS = ["donor_id", "cell_type", "tissue", "suspension_type", "sex", "development_stage"]


def col(node):
    if isinstance(node, h5py.Group):
        cats = node["categories"][:]
        cats = cats.astype(str) if cats.dtype.kind in "SO" else cats
        codes = node["codes"][:]
        out = np.array(cats, dtype=object)[np.clip(codes, 0, None)]
        out[codes < 0] = "NA"
        return out
    v = node[:]
    return v.astype(str) if v.dtype.kind in "SO" else v


name = sys.argv[1]
with h5py.File(DL / FILES[name], "r") as f:
    grp = f["raw"]
    Xm = grp["X"]
    assert Xm.attrs["encoding-type"] == "csr_matrix"
    sym = np.array([str(s) for s in col(grp["var"]["feature_name"])])
    gidx = {}
    for g in GENES:
        hit = np.flatnonzero(sym == g)
        assert len(hit) == 1, f"{name}: {g} matched {len(hit)} features"
        gidx[g] = int(hit[0])
    obs = pd.DataFrame({c: col(f["obs"][c]) for c in OBS})
    indptr = Xm["indptr"][:]
    n = len(indptr) - 1
    assert n == len(obs)
    want = np.array(sorted(gidx.values()))
    names = [g for g, _ in sorted(gidx.items(), key=lambda kv: kv[1])]
    res = np.zeros((n, len(want)), dtype=np.int64)
    tot = np.zeros(n)
    integer = True
    for i in range(0, n, 5000):
        j = min(n, i + 5000)
        a, b = indptr[i], indptr[j]
        d = Xm["data"][a:b].astype(np.float64)
        ind = Xm["indices"][a:b]
        integer &= bool(np.all(d == np.floor(d)))
        rows = np.repeat(np.arange(i, j), np.diff(indptr[i:j + 1]))
        tot[i:j] = np.bincount(rows - i, weights=d, minlength=j - i)
        m = np.isin(ind, want)
        np.add.at(res, (rows[m], np.searchsorted(want, ind[m])), d[m].astype(np.int64))
    assert integer, f"{name}: raw matrix holds non-integer values"
for k, g in enumerate(names):
    obs[g] = res[:, k]
obs["total"] = tot
donors = sorted(obs.donor_id.unique())
obs["donor"] = obs.donor_id.map({d: f"D{k + 1:02d}" for k, d in enumerate(donors)})
obs = obs.drop(columns="donor_id")
obs.to_csv(WORK / f"cells_{name}.tsv.gz", sep="\t", index=False, compression="gzip")
print(name, obs.shape, "FMO3 counts", int(obs.FMO3.sum()))
