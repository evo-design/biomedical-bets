"""Single-cell and single-nucleus RNA-seq: which heart cells carry F10 RNA in humans and in mice.

Inputs (fetch_data.sh): CELLxGENE Census 2023-12-15 source h5ads of the adult human heart (Litvinukova et al. 2020,
d4e69e01) and of the Tabula Muris Senis heart (10x 1fe63353, Smart-seq2 1efd4700). Raw counts (raw/X) are read in row blocks; CP10K = counts / total counts x 10,000.
Outputs: results/human_heart_cells.tsv, results/human_heart_cells_by_prep.tsv, results/human_heart_donors.tsv,
results/mouse_heart_cells.tsv.
"""
import h5py
import numpy as np
import pandas as pd

from common import IN, RES, log

GENES = ["F10", "DCN", "PDGFRB", "MYH11", "PTPRC"]


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def read_obs(obs, col):
    g = obs[col]
    if isinstance(g, h5py.Group):
        return dec(g["categories"][:])[g["codes"][:]]
    return dec(g[:])


def counts_for(path, genes, block=20000):
    """Total counts per cell and raw counts of the requested genes, from raw/X (CSR), read in row blocks."""
    with h5py.File(path, "r") as f:
        var = f["raw"]["var"]
        names = read_obs(var, "feature_name") if "feature_name" in var else dec(var[var.attrs["_index"]][:])
        col = {}
        for g in genes:
            hit = np.where(names == g)[0]
            if len(hit) != 1:
                raise SystemExit(f"{path.name}: {g} found {len(hit)} times")
            col[g] = hit[0]
        X = f["raw"]["X"]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        tot = np.zeros(n)
        out = {g: np.zeros(n) for g in genes}
        targets = np.array([col[g] for g in genes])
        for a in range(0, n, block):
            b = min(n, a + block)
            lo, hi = indptr[a], indptr[b]
            ind = X["indices"][lo:hi]
            dat = X["data"][lo:hi]
            rows = np.repeat(np.arange(b - a), np.diff(indptr[a:b + 1]))
            tot[a:b] += np.bincount(rows, weights=dat, minlength=b - a)
            for g, c in zip(genes, targets):
                m = ind == c
                out[g][a:b] += np.bincount(rows[m], weights=dat[m], minlength=b - a)
        obs = {c: read_obs(f["obs"], c) for c in f["obs"].keys()
               if c in ("cell_type", "tissue", "cell_source", "donor_id", "development_stage", "is_primary_data")}
    df = pd.DataFrame(obs)
    df["total"] = tot
    for g in genes:
        df[g] = out[g]
    if (df.total <= 0).any():
        raise SystemExit(f"{path.name}: cells with zero counts")
    return df


def summarize(df, keys):
    rows = []
    for k, d in df.groupby(keys, observed=True):
        k = k if isinstance(k, tuple) else (k,)
        rec = dict(zip(keys, k))
        rec["n_cells"] = len(d)
        for g in GENES:
            rec[f"{g}_cp10k"] = float((d[g] / d.total).mean() * 1e4)
            rec[f"{g}_frac"] = float((d[g] > 0).mean())
        rows.append(rec)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ adult human heart (Litvinukova et al. 2020)
h = counts_for(IN / "cxg" / "d4e69e01-3ba2-4d6b-a15d-e7048f78f22e.h5ad", GENES)
h["chamber"] = np.where(h.tissue.str.contains("atrium"), "Atria", "Ventricles")
h["prep"] = np.where(h.cell_source.str.contains("Nuclei"), "nuclei", "cells")
log("human cells", len(h), h.chamber.value_counts().to_dict(), h.prep.value_counts().to_dict())
H = summarize(h, ["chamber", "cell_type"]).sort_values(["chamber", "cell_type"])
H.to_csv(RES / "human_heart_cells.tsv", sep="\t", index=False)
Hp = summarize(h, ["prep", "chamber", "cell_type"]).sort_values(["prep", "chamber", "cell_type"])
Hp.to_csv(RES / "human_heart_cells_by_prep.tsv", sep="\t", index=False)
log(H[["chamber", "cell_type", "n_cells", "F10_cp10k", "F10_frac"]].round(4).to_string())
# per donor and chamber: fibroblasts and mural cells, donors with at least 50 such cells
st = h[h.cell_type.isin(["fibroblast", "pericyte", "smooth muscle cell"])].copy()
st["group"] = np.where(st.cell_type == "fibroblast", "fibroblast", "mural")
D = summarize(st, ["donor_id", "chamber", "group"])
D = D[D.n_cells >= 50].sort_values(["group", "chamber", "donor_id"])
D.to_csv(RES / "human_heart_donors.tsv", sep="\t", index=False)
del h, st

# ------------------------------------------------------------------ Tabula Muris Senis heart (3 months and older)
mrows = []
for key, ds in [("10x", "1fe63353-9e75-4824-aa30-ed8d84be748c"), ("Smart-seq2", "1efd4700-87dd-4b45-8762-11ba3fea7a65")]:
    m = counts_for(IN / "cxg" / f"{ds}.h5ad", [g[0] + g[1:].lower() for g in GENES])
    m = m.rename(columns={g[0] + g[1:].lower(): g for g in GENES})
    m = m[~m.development_stage.isin(["4 weeks"])]
    s = summarize(m, ["cell_type"])
    s.insert(0, "platform", key)
    mrows.append(s)
    log("mouse", key, len(m))
Mm = pd.concat(mrows).sort_values(["platform", "cell_type"])
Mm.to_csv(RES / "mouse_heart_cells.tsv", sep="\t", index=False)
log(Mm[["platform", "cell_type", "n_cells", "F10_cp10k", "F10_frac"]].round(4).to_string())

log("DONE 02_cells")
