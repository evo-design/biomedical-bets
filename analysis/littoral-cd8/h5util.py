"""Read a few gene columns from a CSR matrix stored in an h5ad file, without loading the whole matrix."""
import h5py
import numpy as np
import pandas as pd


def decode(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a], dtype=object)


def read_column(group, name):
    """Return an obs/var column (categorical or plain) as an object array."""
    x = group[name]
    if isinstance(x, h5py.Group):  # categorical
        cats = decode(x["categories"][:])
        codes = x["codes"][:]
        out = np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
        return out
    return decode(x[:])


def csr_columns(grp, cols, n_rows, chunk=20_000_000):
    """Dense (n_rows x len(cols)) array of the requested column indices from a CSR group."""
    indptr = grp["indptr"][:]
    col_pos = {c: i for i, c in enumerate(cols)}
    want = np.array(sorted(col_pos))
    out = np.zeros((n_rows, len(cols)), dtype=np.float64)
    nnz = int(indptr[-1])
    row_of = np.repeat(np.arange(n_rows), np.diff(indptr))
    for start in range(0, nnz, chunk):
        stop = min(nnz, start + chunk)
        idx = grp["indices"][start:stop]
        dat = grp["data"][start:stop]
        m = np.isin(idx, want)
        if m.any():
            rows = row_of[start:stop][m]
            pos = np.array([col_pos[c] for c in idx[m]])
            np.add.at(out, (rows, pos), dat[m])
    return out


def gene_matrix(path, genes, matrix="raw/X", var_group=None, name_field="feature_name"):
    """Return a cells x genes DataFrame of counts for the listed gene symbols (first match per symbol)."""
    with h5py.File(path, "r") as h:
        vg = h[var_group] if var_group else (h["raw/var"] if matrix.startswith("raw") else h["var"])
        names = read_column(vg, name_field)
        n_rows = h["obs"][h["obs"].attrs["_index"]].shape[0]
        cols, found = [], []
        for g in genes:
            hit = np.where(names == g)[0]
            if len(hit) == 0:
                print(f"WARNING: {g} not found in {path} ({matrix})")
                continue
            cols.append(int(hit[0])); found.append(g)
        dense = csr_columns(h[matrix], cols, n_rows)
    return pd.DataFrame(dense, columns=found)


def row_totals(path, matrix="raw/X", chunk=20_000_000):
    """Total counts per row of a CSR matrix."""
    with h5py.File(path, "r") as h:
        grp = h[matrix]
        indptr = grp["indptr"][:]
        n_rows = len(indptr) - 1
        tot = np.zeros(n_rows)
        nnz = int(indptr[-1])
        row_of = np.repeat(np.arange(n_rows), np.diff(indptr))
        for start in range(0, nnz, chunk):
            stop = min(nnz, start + chunk)
            np.add.at(tot, row_of[start:stop], grp["data"][start:stop])
    return tot


def obs_frame(path, fields):
    with h5py.File(path, "r") as h:
        o = h["obs"]
        return pd.DataFrame({f: read_column(o, f) for f in fields})
