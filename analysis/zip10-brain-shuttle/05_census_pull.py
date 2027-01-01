"""Pull endothelial and erythroid-precursor counts from CELLxGENE Census (a cached download step).

    python 05_census_pull.py obs          # cell metadata; choose up to 200 cells per group (seeded)
    python 05_census_pull.py x <i> <n>    # shard i of n: sum raw counts of the chosen cells per group
    python 05_census_pull.py merge        # merge shards; gene presence per dataset

Census release 2025-11-08 (long-term support), Homo sapiens, primary data only (is_primary_data), disease "normal".
A group is one dataset x donor x tissue x cell type x assay x suspension type x development stage x tissue type. Up to
200 cells per group are drawn at random (numpy default_rng(0) over the metadata sorted by soma_joinid) to bound the
download; per-group sums of raw counts over the 20,080 protein-coding genes, the number of cells with a nonzero count,
and the summed per-cell totals over all genes (raw_sum) are written to DATA/zip10-brain-shuttle/census/. This step needs
cellxgene_census (we used 1.18.0 with tiledbsoma 2.3.0); every later step reads only its outputs.
"""
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import OWN

CENSUS_VERSION = "2025-11-08"
OUT = OWN / "census"
OUT.mkdir(parents=True, exist_ok=True)
CAP = 200
CHUNK = 10000

# Vascular endothelial cell types (Cell Ontology labels in this release). Lymphatic and corneal endothelium are left
# out; retinal endothelium is pulled but treated as a barrier endothelium, not as a peripheral comparator.
EC_TYPES = [
    "endothelial cell", "capillary endothelial cell", "blood vessel endothelial cell", "vein endothelial cell",
    "endothelial cell of vascular tree", "endothelial cell of artery", "endothelial cell of venule",
    "cardiac endothelial cell", "cardiac blood vessel endothelial cell", "endothelial tip cell",
    "pulmonary capillary endothelial cell", "endothelial cell of arteriole", "fenestrated endothelial cell",
    "vein endothelial cell of respiratory system", "endothelial cell of placenta", "endothelial cell of hepatic sinusoid",
    "lung endothelial cell", "pulmonary artery endothelial cell", "endothelial cell of pericentral hepatic sinusoid",
    "endothelial cell of uterus", "alveolar capillary type 1 endothelial cell", "prostate gland microvascular endothelial cell",
    "cerebral cortex endothelial cell", "endothelial cell of periportal hepatic sinusoid", "gut endothelial cell",
    "alveolar capillary type 2 endothelial cell", "endothelial stalk cell", "lung microvascular endothelial cell",
    "retinal blood vessel endothelial cell", "colon endothelial cell", "kidney capillary endothelial cell",
    "peritubular capillary endothelial cell", "glomerular capillary endothelial cell", "glomerular endothelial cell",
    "endothelial cell of sinusoid", "endothelial cell of coronary artery",
]
# Erythroid precursors (the cells that carry transferrin receptor 1 in marrow and blood).
ERY_TYPES = [
    "erythroblast", "erythroid progenitor cell", "erythroid lineage cell", "reticulocyte", "basophilic erythroblast",
    "polychromatophilic erythroblast", "orthochromatic erythroblast", "proerythroblast",
    "erythroid progenitor cell, mammalian", "enucleated reticulocyte",
]
OBS_COLS = ["soma_joinid", "dataset_id", "donor_id", "tissue", "tissue_general", "tissue_type", "cell_type", "assay",
            "suspension_type", "development_stage", "raw_sum"]
KEY = ["dataset_id", "donor_id", "tissue", "tissue_general", "tissue_type", "cell_type", "assay", "suspension_type",
       "development_stage"]


def open_census():
    import cellxgene_census as cc
    return cc.open_soma(census_version=CENSUS_VERSION)


def step_obs():
    t = time.time()
    types = EC_TYPES + ERY_TYPES
    filt = ("is_primary_data == True and disease == 'normal' and cell_type in ["
            + ", ".join(repr(x) for x in types) + "]")
    with open_census() as c:
        exp = c["census_data"]["homo_sapiens"]
        obs = exp.obs.read(value_filter=filt, column_names=OBS_COLS).concat().to_pandas()
        var = exp.ms["RNA"].var.read(column_names=["soma_joinid", "feature_id", "feature_name", "feature_type"]
                                     ).concat().to_pandas()
        ds = c["census_info"]["datasets"].read().concat().to_pandas()
    print(f"obs rows {len(obs):,} in {time.time() - t:.0f} s", flush=True)
    if len(obs) == 0:
        raise RuntimeError("Census returned no cells for the filter")
    for k in KEY:
        obs[k] = obs[k].astype(str)
    obs = obs.sort_values("soma_joinid").reset_index(drop=True)
    obs["u"] = np.random.default_rng(0).random(len(obs))
    obs["gid"] = obs.groupby(KEY, sort=True, observed=True).ngroup()
    obs["n_in_group"] = obs.groupby("gid")["gid"].transform("size")
    obs["order"] = obs.groupby("gid")["u"].rank(method="first")
    sel = obs[obs["order"] <= CAP].copy()
    groups = (sel.groupby("gid").agg(**{k: (k, "first") for k in KEY}, n_cells=("soma_joinid", "size"),
                                     raw_sum=("raw_sum", "sum")).reset_index())
    allg = obs.groupby("gid").size().rename("n_cells_all").reset_index()
    groups = groups.merge(allg, on="gid")
    groups.to_csv(OUT / "groups.tsv", sep="\t", index=False)
    sel[["soma_joinid", "gid"]].to_parquet(OUT / "selected_cells.parquet", index=False)
    var = var[var["feature_type"] == "protein_coding"].sort_values("soma_joinid").reset_index(drop=True)
    var.to_csv(OUT / "genes.tsv", sep="\t", index=False)
    keep = ["dataset_id", "collection_id", "collection_name", "collection_doi", "dataset_title", "dataset_total_cell_count"]
    ds[[k for k in keep if k in ds.columns]].to_csv(OUT / "datasets.tsv", sep="\t", index=False)
    print(f"groups {len(groups):,}; selected cells {len(sel):,}; genes {len(var):,}", flush=True)


def step_x(i, n):
    """Sum counts per group for shard i of n. Each chunk of CHUNK cells is saved as it finishes, so a preempted and
    requeued job resumes where it stopped."""
    import tiledbsoma as soma
    sel = pd.read_parquet(OUT / "selected_cells.parquet").sort_values("soma_joinid").reset_index(drop=True)
    var = pd.read_csv(OUT / "genes.tsv", sep="\t")
    ngroups = int(pd.read_csv(OUT / "groups.tsv", sep="\t")["gid"].max()) + 1
    block = np.array_split(np.arange(len(sel)), n)[i]
    sel = sel.iloc[block]
    vids = var["soma_joinid"].to_numpy()
    shape = (ngroups, len(var))
    cdir = OUT / "chunks"
    cdir.mkdir(exist_ok=True)
    starts = list(range(0, len(sel), CHUNK))
    t = time.time()
    with open_census() as c:
        exp = c["census_data"]["homo_sapiens"]
        for k, s in enumerate(starts):
            f_s = cdir / f"shard{i}of{n}_chunk{k:04d}_sums.npz"
            f_e = cdir / f"shard{i}of{n}_chunk{k:04d}_nexpr.npz"
            if f_s.exists() and f_e.exists():
                continue
            part = sel.iloc[s:s + CHUNK]
            ids = part["soma_joinid"].to_numpy()
            gids = part["gid"].to_numpy()
            rows, cols, vals = [], [], []
            with exp.axis_query("RNA", obs_query=soma.AxisQuery(coords=(ids,)),
                                var_query=soma.AxisQuery(coords=(vids,))) as q:
                for tbl in q.X("raw").tables():
                    o = tbl["soma_dim_0"].to_numpy()
                    v = tbl["soma_dim_1"].to_numpy()
                    oi = np.searchsorted(ids, o)
                    vi = np.searchsorted(vids, v)
                    if not (np.all(ids[oi] == o) and np.all(vids[vi] == v)):
                        raise RuntimeError("Census returned cells or genes outside the query")
                    rows.append(gids[oi])
                    cols.append(vi)
                    vals.append(tbl["soma_data"].to_numpy().astype(np.float64))
            if not rows:
                raise RuntimeError(f"shard {i} chunk {k}: Census returned no counts for {len(ids)} cells")
            r, cc_, x = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
            m = sp.coo_matrix((x, (r, cc_)), shape=shape).tocsr()
            m.sum_duplicates()
            e = sp.coo_matrix(((x > 0).astype(np.float64), (r, cc_)), shape=shape).tocsr()
            e.sum_duplicates()
            for mat, f in ((m, f_s), (e, f_e)):
                tmp = f.with_name(f.stem + ".tmp.npz")
                sp.save_npz(tmp, mat)
                tmp.rename(f)
            print(f"shard {i}: chunk {k + 1}/{len(starts)}, {s + len(part):,}/{len(sel):,} cells, "
                  f"{time.time() - t:.0f} s", flush=True)
    sums = sp.csr_matrix(shape, dtype=np.float64)
    nexpr = sp.csr_matrix(shape, dtype=np.float64)
    for k in range(len(starts)):
        sums = sums + sp.load_npz(cdir / f"shard{i}of{n}_chunk{k:04d}_sums.npz")
        nexpr = nexpr + sp.load_npz(cdir / f"shard{i}of{n}_chunk{k:04d}_nexpr.npz")
    sp.save_npz(OUT / f"shard_{i}_of_{n}_sums.npz", sums.tocsr())
    sp.save_npz(OUT / f"shard_{i}_of_{n}_nexpr.npz", nexpr.tocsr())
    (OUT / f"shard_{i}_of_{n}.done").write_text(f"{len(sel)} cells\n")


def step_merge(n):
    import cellxgene_census as cc
    sums = nexpr = None
    for i in range(n):
        if not (OUT / f"shard_{i}_of_{n}.done").exists():
            raise RuntimeError(f"shard {i} of {n} is missing")
        a = sp.load_npz(OUT / f"shard_{i}_of_{n}_sums.npz")
        b = sp.load_npz(OUT / f"shard_{i}_of_{n}_nexpr.npz")
        sums = a if sums is None else sums + a
        nexpr = b if nexpr is None else nexpr + b
    groups = pd.read_csv(OUT / "groups.tsv", sep="\t")
    got = np.asarray(nexpr.sum(axis=1)).ravel()
    empty = groups.loc[got == 0, "gid"].tolist()
    if empty:
        print(f"WARNING: {len(empty)} groups have no counts in protein-coding genes: {empty[:10]}", flush=True)
    sp.save_npz(OUT / "sums.npz", sums.tocsr())
    sp.save_npz(OUT / "nexpr.npz", nexpr.tocsr())
    var = pd.read_csv(OUT / "genes.tsv", sep="\t")
    with open_census() as c:
        pm = cc.get_presence_matrix(c, "Homo sapiens", "RNA")
        ds = c["census_info"]["datasets"].read(column_names=["soma_joinid", "dataset_id"]).concat().to_pandas()
    pm = pm.tocsr()[:, var["soma_joinid"].to_numpy()]
    used = sorted(groups["dataset_id"].unique())
    rows = ds.set_index("dataset_id").loc[used, "soma_joinid"].to_numpy()
    pres = pd.DataFrame({"dataset_id": used})
    sp.save_npz(OUT / "presence.npz", sp.csr_matrix(pm[rows, :]))
    pres.to_csv(OUT / "presence_datasets.tsv", sep="\t", index=False)
    (OUT / "DONE").write_text(f"Census {CENSUS_VERSION}; {len(groups)} groups; {n} shards\n")
    print("merged", sums.shape, flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "obs":
        step_obs()
    elif mode == "x":
        step_x(int(sys.argv[2]), int(sys.argv[3]))
    elif mode == "merge":
        step_merge(int(sys.argv[2]))
    else:
        raise SystemExit(__doc__)
