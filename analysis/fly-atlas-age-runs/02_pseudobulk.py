"""Read the deposited head and body h5ad files of GSE218661 and write
  results/cells_by_dataset.tsv  nuclei per tissue x dataset label (AFCA or FCA) x sex x age
  results/sample_qc.tsv         per-library nuclei, median counts and genes per nucleus (30-70 days)
  WORK/pb_<tissue>.npz          pseudobulk counts per library x cell type (30-70 days)
The files hold log-normalized expression without a raw layer, so counts are reconstructed as expm1(X) rescaled to each
nucleus's total_counts. Cell types: every broad annotation (afca_annotation_broad) and the fine annotation
"ensheathing glial cell", each with at least MIN_CELLS_TYPE nuclei from 30 to 70 days."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from common import MIN_CELLS_TYPE, RES, WORK, write_tsv  # noqa: E402

samples = pd.read_csv(RES / "samples.tsv", sep="\t")
RUN = {(r.tissue, r.sex, int(r.age), r.rep): int(r.run) for r in samples.itertuples()}
FINE = ["ensheathing glial cell"]
cells_rows, qc_rows = [], []
for part in ("head", "body"):
    a = ad.read_h5ad(WORK / f"afca_{part}.h5ad")
    obs = a.obs.copy()
    print(part, a.shape, flush=True)
    ct = obs.groupby(["dataset", "sex", "age"], observed=True).size().reset_index(name="n_cells")
    ct.insert(0, "tissue", part)
    cells_rows.append(ct)
    m = obs.index.str.extract(r"_(AFCA)_(female|male)_(head|body)_(\d+)_(S\d+)$")
    is_afca = (obs["dataset"].astype(str) == "AFCA").values
    if (m[0].notna().values != is_afca).any():
        raise ValueError(f"{part}: nucleus names and dataset labels disagree")
    if (m[2].dropna() != part).any():
        raise ValueError(f"{part}: tissue in nucleus names differs from the file")
    sx, ag, rp = m[1].values, m[3].values, m[4].values
    keep = np.where(is_afca)[0]
    if not ((sx[keep] == obs["sex"].astype(str).values[keep]).all()
            and (ag[keep].astype(int) == obs["age"].astype(int).values[keep]).all()):
        raise ValueError(f"{part}: nucleus names and sex or age labels disagree")
    sample = np.array([f"{s}_{g}_{r}" if k else "" for s, g, r, k in zip(sx, ag, rp, is_afca)], dtype=object)
    runs = [RUN[(part, s, int(g), r)] for s, g, r in zip(sx[keep], ag[keep], rp[keep])]
    q = pd.DataFrame({"sample": sample[keep], "sex": sx[keep], "age": ag[keep].astype(int), "rep": rp[keep], "run": runs,
                      "total_counts": obs["total_counts"].values[keep], "n_genes": obs["n_genes_by_counts"].values[keep]})
    qs = q.groupby(["sample", "sex", "age", "rep", "run"]).agg(
        n_cells=("total_counts", "size"), median_counts=("total_counts", "median"),
        median_genes=("n_genes", "median")).reset_index()
    qs.insert(0, "tissue", part)
    qc_rows.append(qs)
    X = a.X.tocsr().astype(np.float64)
    X.data = np.expm1(X.data)
    rs = np.asarray(X.sum(1)).ravel()
    C = (sp.diags(obs["total_counts"].values.astype(float) / rs) @ X).tocsr()
    del X
    out = {}
    for level, names in (("afca_annotation_broad", None), ("afca_annotation", FINE)):
        lab = obs[level].astype(str).values
        for name in sorted(set(lab[keep])):
            if names is not None and name not in names:
                continue
            ii = keep[lab[keep] == name]
            if len(ii) < MIN_CELLS_TYPE:
                continue
            us = np.array(sorted(set(sample[ii])), dtype=object)
            rows = pd.Index(us).get_indexer(sample[ii])
            M = sp.csr_matrix((np.ones(len(ii)), (rows, np.arange(len(ii)))), shape=(len(us), len(ii)))
            out[f"{level}|{name}"] = (us, np.asarray((M @ C[ii]).todense()), np.asarray(M.sum(1)).ravel())
            print(part, level, name, len(ii), "nuclei,", len(us), "libraries", flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    keys = sorted(out)
    np.savez_compressed(WORK / f"pb_{part}.npz", genes=np.array(a.var_names, dtype=str), keys=np.array(keys, dtype=str),
                        **{f"s{i}": out[k][0].astype(str) for i, k in enumerate(keys)},
                        **{f"p{i}": out[k][1] for i, k in enumerate(keys)},
                        **{f"n{i}": out[k][2] for i, k in enumerate(keys)})
    del a, C
write_tsv(pd.concat(cells_rows).sort_values(["tissue", "dataset", "sex", "age"]), RES / "cells_by_dataset.tsv")
write_tsv(pd.concat(qc_rows).sort_values(["tissue", "sex", "age", "rep"]), RES / "sample_qc.tsv")
