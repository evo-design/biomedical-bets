"""Stream the raw counts of the Human Lung Cell Atlas (full) and keep, for every cell of the five studies that
include IPF lungs (IPF and control donors only), its library size and the counts of a small gene panel.

The file is read with h5py, block by block over the compressed sparse rows of raw/X, so memory stays small.
Output: ${BB_DATA}/jnk3-ipf-fibroblasts/work/hlca_panel_counts.parquet (one row per cell). About 4 minutes.
"""
import time

import h5py
import numpy as np
import pandas as pd

from common import CTRL_CONDITIONS, HLCA, INDEP, INT, IPF_CONDITIONS, MAIN, PANEL

f = h5py.File(HLCA, "r")


def col(name):
    g = f["obs"][name]
    if isinstance(g, h5py.Group):           # categorical
        cats = g["categories"][:].astype(str)
        codes = g["codes"][:]
        return pd.Series(np.where(codes >= 0, cats[np.clip(codes, 0, None)], None))
    v = g[:]
    return pd.Series(v.astype(str) if v.dtype.kind in "SO" else v)


COLS = ["study", "lung_condition", "donor_id", "core_or_extension", "ann_level_2", "ann_level_3", "ann_level_4",
        "transf_ann_level_3_label", "transf_ann_level_4_label"]
obs = pd.DataFrame({c: col(c) for c in COLS})
obs["row"] = np.arange(len(obs))
fib_studies = sorted(obs.loc[obs.lung_condition.astype(str).str.contains("IPF|fibrosis", case=False), "study"].unique())
print("studies with IPF or fibrosis donors:", fib_studies, flush=True)
assert fib_studies == sorted(MAIN + INDEP), fib_studies
obs = obs[obs.study.isin(fib_studies) & obs.lung_condition.isin(IPF_CONDITIONS + CTRL_CONDITIONS)]
obs = obs.sort_values("row").reset_index(drop=True)
rows = obs.row.values
print("cells kept:", len(rows), flush=True)

g = f["raw/var/feature_name"]
names = g["categories"][:].astype(str)[g["codes"][:]]
gidx = {n: i for i, n in enumerate(names)}
missing = [x for x in PANEL if x not in gidx]
assert not missing, missing
lut = np.full(len(names), -1, dtype=np.int32)
lut[[gidx[x] for x in PANEL]] = np.arange(len(PANEL))

indptr = f["raw/X/indptr"][:]
IND, DAT = f["raw/X/indices"], f["raw/X/data"]
N = indptr.shape[0] - 1
sel = np.zeros(N, dtype=bool)
sel[rows] = True
pos = np.full(N, -1, dtype=np.int64)
pos[rows] = np.arange(len(rows))
out = np.zeros((len(rows), len(PANEL)), dtype=np.float64)
lib = np.zeros(len(rows), dtype=np.float64)
B = 25000
t0 = time.time()
for s in range(0, N, B):
    e = min(N, s + B)
    if not sel[s:e].any():
        continue
    a, b = indptr[s], indptr[e]
    ind, dat = IND[a:b], DAT[a:b]
    rid = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
    m = sel[rid]
    rid, ind, dat = rid[m], ind[m], dat[m]
    p = pos[rid]
    lib += np.bincount(p, weights=dat, minlength=len(rows))
    j = lut[ind]
    k = j >= 0
    np.add.at(out, (p[k], j[k]), dat[k])
    if (s // B) % 20 == 0:
        print(f"rows {s}/{N}, {time.time() - t0:.0f} s", flush=True)

res = obs.drop(columns="row").copy()
res["lib_size"] = lib
for j, gname in enumerate(PANEL):
    res["g_" + gname] = out[:, j]
res.to_parquet(INT / "hlca_panel_counts.parquet", index=False)
print("done", res.shape, f"{time.time() - t0:.0f} s", flush=True)
