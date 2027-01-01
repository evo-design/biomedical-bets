"""Per-donor pseudobulk of raw counts from one CZ CELLxGENE Discover h5ad, streamed by row blocks (all selected cells).

Usage: 00_pb_h5ad.py <h5ad> <dataset_id> <human|mouse> <outdir>

Called by fetch_data.sh only when a table is missing. Cells are kept if they are primary data, labeled normal, have a
numeric age (human: at least 20 years; censored labels such as '80 year-old and over' are excluded; mouse: any age, in
months), and belong to a mapped cell class (human: oligodendrocyte, OPC, astrocyte, microglia, endothelial cell,
pericyte, or neuron; mouse: oligodendrocyte or OPC). Donor x class groups with at least 20 cells are summed.
Writes <outdir>/<dataset_id>.counts.npy (float32, groups x genes), .genes.tsv (Ensembl ids), .meta.tsv."""
import re
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

path, ds, species, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
out.mkdir(parents=True, exist_ok=True)


def read_col(g, name):
    o = g[name]
    if isinstance(o, h5py.Group):
        codes = o["codes"][:]
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in o["categories"][:]], dtype=object)
        res = np.empty(len(codes), dtype=object)
        m = codes >= 0
        res[m] = cats[codes[m]]
        res[~m] = None
        return res
    a = o[:]
    if a.dtype.kind in "SO":
        a = np.array([x.decode() if isinstance(x, bytes) else x for x in a], dtype=object)
    return a


def index_of(g):
    k = g.attrs.get("_index", "_index")
    k = k.decode() if isinstance(k, bytes) else k
    return read_col(g, k)


CT = {"astrocyte": "AST", "astrocyte of the cerebral cortex": "AST", "hippocampal astrocyte": "AST",
      "oligodendrocyte": "OLG", "oligodendrocyte precursor cell": "OPC", "microglial cell": "MG",
      "mature microglial cell": "MG", "endothelial cell": "EC", "endothelial cell of vascular tree": "EC",
      "capillary endothelial cell": "EC", "pericyte": "PC"}


def cls(c):
    if c in CT:
        return CT[c]
    if c is None:
        return None
    if (("neuron" in c or "interneuron" in c or "Purkinje" in c or "granule cell" in c or "pyramidal" in c)
            and "progenitor" not in c and "neuroblast" not in c):
        return "NEU"
    return None


def age(s):
    s = str(s)
    if species == "human":
        m = re.match(r"^(\d+)-year-old( human)? stage$", s)
        return float(m.group(1)) if m else np.nan
    m = re.match(r"^(\d+)[- ]month-old stage( and over)?$", s)
    if m:
        return float(m.group(1))
    m = re.match(r"^(\d+)[- ]week-old stage$", s)
    if m:
        return float(m.group(1)) * 7 / 30.44
    return np.nan


with h5py.File(path, "r") as f:
    obs = f["obs"]
    o = pd.DataFrame({c: read_col(obs, c) for c in
                      ["donor_id", "cell_type", "development_stage", "disease", "is_primary_data", "sex", "assay"]})
    o["age"] = o.development_stage.map(age)
    if species == "mouse":
        o["ct"] = o.cell_type.map({"oligodendrocyte": "OLG", "oligodendrocyte precursor cell": "OPC"})
    else:
        o["ct"] = o.cell_type.map(cls)
    prim = o.is_primary_data.astype(str).isin(["True", "true", "1"])
    sel = (o.disease == "normal") & prim & (o.age >= (20 if species == "human" else 0)) & o.ct.notna()
    o["grp"] = np.where(sel, o.donor_id.astype(str) + "|" + o.ct.astype(str), None)
    cnt = o[sel].groupby("grp").size()
    good = cnt[cnt >= 20].index
    o.loc[~o.grp.isin(good), "grp"] = None
    grps = sorted(good)
    gi = pd.Index(grps).get_indexer(o.grp.fillna("__none__"))
    print(ds, "cells", len(o), "selected", int((gi >= 0).sum()), "groups", len(grps), flush=True)
    if "raw" in f and "X" in f["raw"]:
        Xg, vg = f["raw"]["X"], f["raw"]["var"]
    else:
        Xg, vg = f["X"], f["var"]
    enc = Xg.attrs.get("encoding-type", b"")
    enc = enc.decode() if isinstance(enc, bytes) else enc
    if enc != "csr_matrix":
        raise RuntimeError(f"unsupported encoding {enc}")
    genes = index_of(vg)
    ng = len(genes)
    indptr = Xg["indptr"][:]
    acc = np.zeros((len(grps), ng), dtype=np.float64)
    rows = np.where(gi >= 0)[0]
    if len(rows) == 0:
        raise RuntimeError("no selected cells")
    B, t0, nonint, chk = 40000, time.time(), 0, 0
    for s in range(rows.min(), rows.max() + 1, B):
        e = min(s + B, len(o))
        g = gi[s:e]
        if (g >= 0).sum() == 0:
            continue
        a, b = indptr[s], indptr[e]
        X = sp.csr_matrix((Xg["data"][a:b], Xg["indices"][a:b], indptr[s:e + 1] - a), shape=(e - s, ng))
        if chk < 3:
            nonint += int(np.sum(np.abs(X.data - np.round(X.data)) > 1e-6))
            chk += 1
        k = np.where(g >= 0)[0]
        M = sp.csr_matrix((np.ones(len(k)), (g[k], k)), shape=(len(grps), e - s))
        acc += (M @ X).toarray()
        print(f"rows {e}/{len(o)} {time.time() - t0:.0f}s", flush=True)
    if nonint > 0:
        raise RuntimeError("matrix does not look like raw counts")
meta = (o[o.grp.notna()].groupby("grp")
        .agg(donor_id=("donor_id", "first"), stage=("development_stage", "first"), ct=("ct", "first"),
             age=("age", "first"), sex=("sex", "first"),
             assay=("assay", lambda x: ";".join(sorted(set(map(str, x))))), n_cells=("ct", "size"))
        .reindex(grps))
meta["dataset_id"] = ds
np.save(out / f"{ds}.counts.npy", acc.astype(np.float32))
pd.Series(genes).to_csv(out / f"{ds}.genes.tsv", sep="\t", index=False, header=False)
meta.to_csv(out / f"{ds}.meta.tsv", sep="\t")
print("saved", acc.shape)
