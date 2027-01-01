"""DPEP1 detection in four CELLxGENE single-cell datasets: human and mouse lung, human and mouse prostate.

For every group of cells (obs columns given below, plus is_primary_data) the script counts the cells with at least one
raw count of DPEP1 (Dpep1 in mouse) and of two fibroblast markers. Raw counts come from raw/X when present, else X;
the script checks that the values are integers. Only primary cells are kept. Writes one table per dataset
(results/cxg_<label>.tsv) and results/cxg_summary.tsv with the cell classes the page uses:

  human lung fibroblasts      Travaglini et al. 2020, normal lung tissue, cell types fibroblast + myofibroblast cell
  human lung plasma cells     same dataset, plasma cell, lung tissue only (the dataset also holds blood cells)
  mouse lung mesenchyme       murine lung atlas, early adult stage, mesenchymal cell + mesenchymal stem cell
  human prostate fibroblasts  Joseph et al. 2021, normal prostate, glandular + nonglandular fibroblasts
  mouse prostate fibroblasts  Joseph et al. 2021, mouse, fibroblast + fibroblast of connective tissue of prostate
                              (the authors' prostate, urethral, and ductal fibroblasts), from prostate and urethra
                              dissections; also the subset from prostate dissections alone
The human prostate table is also split by donor and the mouse prostate table by tissue and sample, for the per-sample
ranges in numbers.json.
"""
import h5py
import numpy as np
import pandas as pd

from common import IN, RES, log

DATASETS = {  # label: (dataset id, genes, obs columns)
    "human_lung": ("8c42cfd0-0b0a-46d5-910c-fc833d83c45e", ["DPEP1", "COL1A2", "PDGFRA"],
                   ["cell_type", "disease", "tissue"]),
    "mouse_lung": ("047d57f2-4d14-45de-aa98-336c6f583750", ["Dpep1", "Col1a2", "Pdgfra"],
                   ["cell_type", "development_stage"]),
    "human_prostate": ("574e9f9e-f8b4-41ef-bf19-89a9964fd9c7", ["DPEP1", "COL1A2", "PDGFRA"],
                       ["cell_type", "disease", "donor_id"]),
    "mouse_prostate": ("2a262b59-7936-4ecd-b656-248247a0559f", ["Dpep1", "Col1a2", "Pdgfra"],
                       ["cell_type", "tissue", "Sample"]),
}
CLASSES = [  # (class, dataset label, filters {column: allowed values}, gene)
    ("human_lung_fibroblast", "human_lung", {"disease": ["normal"], "tissue": ["lung"],
                                             "cell_type": ["fibroblast", "myofibroblast cell"]}, "DPEP1"),
    ("human_lung_plasma", "human_lung", {"disease": ["normal"], "tissue": ["lung"], "cell_type": ["plasma cell"]},
     "DPEP1"),
    ("mouse_lung_mesenchyme", "mouse_lung", {"development_stage": ["early adult stage"],
                                             "cell_type": ["mesenchymal cell", "mesenchymal stem cell"]}, "Dpep1"),
    ("human_prostate_fibroblast", "human_prostate",
     {"disease": ["normal"], "cell_type": ["fibroblast of connective tissue of glandular part of prostate",
                                           "fibroblast of connective tissue of nonglandular part of prostate"]}, "DPEP1"),
    ("mouse_prostate_fibroblast", "mouse_prostate",
     {"cell_type": ["fibroblast", "fibroblast of connective tissue of prostate"]}, "Dpep1"),
    ("mouse_prostate_gland_fibroblast", "mouse_prostate",
     {"tissue": ["prostate gland"], "cell_type": ["fibroblast", "fibroblast of connective tissue of prostate"]},
     "Dpep1"),
]


def col(g):
    if isinstance(g, h5py.Group) and "categories" in g:
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]], dtype=object)
        codes = g["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    v = g[:]
    if v.dtype.kind in "SO":
        v = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v], dtype=object)
    return v.astype(str)


def gene_counts(path, genes, gcols):
    """Per-cell raw counts of the genes and the obs columns, read in chunks of the CSR matrix."""
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        missing = [c for c in gcols if c not in obs]
        if missing:
            raise SystemExit(f"{path}: obs columns missing: {missing}")
        meta = pd.DataFrame({c: col(obs[c]) for c in gcols + ["is_primary_data"]})
        grp = f["raw"] if "raw" in f and "X" in f["raw"] else f
        X, var = grp["X"], grp["var"]
        names = col(var["feature_name"]) if "feature_name" in var else col(var[var.attrs["_index"]])
        if X.attrs.get("encoding-type", "") != "csr_matrix":
            raise SystemExit(f"{path}: unsupported matrix encoding {X.attrs.get('encoding-type')}")
        idx = {}
        for g in genes:
            hits = np.where(names == g)[0]
            if len(hits) != 1:
                raise SystemExit(f"{path}: gene {g} found {len(hits)} times")
            idx[g] = int(hits[0])
        indptr = X["indptr"][:]
        n, nnz = len(indptr) - 1, int(indptr[-1])
        vals = {g: np.zeros(n, dtype=np.float32) for g in genes}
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
        meta[g] = vals[g]
    return meta


tables = {}
for label, (ds, genes, gcols) in DATASETS.items():
    path = IN / "cellxgene" / f"{ds}.h5ad"
    meta = gene_counts(path, genes, gcols)
    meta = meta[meta.is_primary_data.astype(str) == "True"]
    rows = []
    for key, sub in meta.groupby(gcols, dropna=False):
        r = dict(zip(gcols, key if isinstance(key, tuple) else (key,)))
        r["n_cells"] = len(sub)
        for g in genes:
            r[f"n_{g}"] = int((sub[g] >= 1).sum())
            r[f"F_{g}"] = float((sub[g] >= 1).mean())
        rows.append(r)
    t = pd.DataFrame(rows).sort_values(gcols).reset_index(drop=True)
    t.insert(0, "dataset", ds)
    t.to_csv(RES / f"cxg_{label}.tsv", sep="\t", index=False, float_format="%.6g")
    tables[label] = t
    log(label, ds, "primary cells", len(meta))

out = []
for cls, label, filt, g in CLASSES:
    t = tables[label]
    m = np.ones(len(t), bool)
    for c, allowed in filt.items():
        miss = set(allowed) - set(t[c])
        if miss:
            raise SystemExit(f"{cls}: values not found in {c}: {miss}")
        m &= t[c].isin(allowed).values
    sub = t[m]
    n, k = int(sub.n_cells.sum()), int(sub[f"n_{g}"].sum())
    byct = sub.groupby("cell_type")[["n_cells", f"n_{g}"]].sum()
    out.append(dict(cls=cls, dataset=sub.dataset.iloc[0], n_cells=n, n_dpep1=k, F_dpep1=k / n,
                    groups="; ".join(f"{ct} ({r.n_cells}, {r[f'n_{g}']})" for ct, r in byct.iterrows())))
res = pd.DataFrame(out)
res.to_csv(RES / "cxg_summary.tsv", sep="\t", index=False, float_format="%.6g")
log(res.to_string())
