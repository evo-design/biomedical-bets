"""Shared settings for the factor-d-fibroblasts analysis: paths, cell-class rules, and an h5ad reader."""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "factor-d-fibroblasts"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

# A cell type counts as fibroblast-like when its CELLxGENE label contains one of these words and is not endothelial.
FIB_WORDS = ("fibroblast", "mesenchymal stem cell", "stromal cell", "adventitial", "fibrocyte", "myofibroblast")
MIN_CELLS = 50  # smallest group reported in the atlas comparison


def is_fib(label):
    s = str(label).lower()
    return any(w in s for w in FIB_WORDS) and "endothel" not in s


def log(*a):
    print(*a, flush=True)


def _col(g):
    if isinstance(g, h5py.Group) and "categories" in g:
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]], dtype=object)
        codes = g["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    v = g[:]
    if v.dtype.kind in "SO":
        v = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v], dtype=object)
    return v.astype(str)


def gene_counts(path, genes, cols):
    """Per-cell raw counts of `genes` and the obs columns `cols`, read from the CSR matrix in chunks.

    Raw counts come from raw/X when present, else X; the selected values must be integers. A gene absent from the
    matrix gets NaN (reported by the caller), and a gene present more than once stops the run.
    """
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        missing = [c for c in cols if c not in obs]
        if missing:
            raise SystemExit(f"{path}: obs columns missing: {missing}")
        meta = pd.DataFrame({c: _col(obs[c]) for c in cols})
        grp = f["raw"] if "raw" in f and "X" in f["raw"] else f
        X, var = grp["X"], grp["var"]
        names = _col(var["feature_name"]) if "feature_name" in var else _col(var[var.attrs["_index"]])
        if X.attrs.get("encoding-type", "") != "csr_matrix":
            raise SystemExit(f"{path}: unsupported matrix encoding {X.attrs.get('encoding-type')}")
        idx = {}
        for g in genes:
            hits = np.where(names == g)[0]
            if len(hits) > 1:
                raise SystemExit(f"{path}: gene {g} found {len(hits)} times")
            if len(hits) == 1:
                idx[g] = int(hits[0])
            else:
                log(f"WARNING {path}: gene {g} absent from the matrix")
        indptr = X["indptr"][:]
        n, nnz = len(indptr) - 1, int(indptr[-1])
        vals = {g: np.zeros(n, dtype=np.float32) for g in idx}
        target = np.array(list(idx.values()))
        nonint = 0
        CH = 50_000_000
        for s in range(0, nnz, CH):
            e = min(nnz, s + CH)
            ind = X["indices"][s:e]
            pos = np.nonzero(np.isin(ind, target))[0]
            if len(pos) == 0:
                continue
            d = X["data"][s:e][pos]
            nonint += int(np.sum(np.abs(d - np.round(d)) > 1e-6))
            rows = np.searchsorted(indptr, pos + s, side="right") - 1
            for g, gi in idx.items():
                m = ind[pos] == gi
                vals[g][rows[m]] = d[m]
        if nonint:
            raise SystemExit(f"{path}: {nonint} non-integer values among the selected genes; not raw counts")
    for g in genes:
        meta[g] = vals[g] if g in vals else np.nan
    return meta


def group_table(meta, cols, genes):
    """Cells and cells with at least one count of each gene, per combination of `cols` (donor kept as a column)."""
    rows = []
    for key, sub in meta.groupby(cols, dropna=False, sort=True):
        r = dict(zip(cols, key if isinstance(key, tuple) else (key,)))
        r["n_cells"] = len(sub)
        for g in genes:
            r[f"n_{g}"] = int((sub[g] >= 1).sum()) if sub[g].notna().all() else -1
        rows.append(r)
    return pd.DataFrame(rows)
