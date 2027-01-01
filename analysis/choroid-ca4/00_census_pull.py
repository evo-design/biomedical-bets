"""Pull summed raw counts of human endothelial cells from the CELLxGENE Census (a cached download step).

    python 00_census_pull.py pull <k> <n>   # shard k of n: sum raw counts per group for its 5,000-cell chunks
    python 00_census_pull.py merge          # add the chunk files into sums.npz and write DONE

Census release 2025-11-08 (long-term support), Homo sapiens, primary data (is_primary_data) labelled disease "normal",
cell types whose label contains "endothel" except corneal and endocardial endothelium. A group is one dataset x tissue
(general and specific) x cell type x donor x assay x suspension type x development stage. Up to 200 cells per group are
kept, chosen at random (numpy default_rng(0) over the metadata, then sorted by soma_joinid), to bound the download. The
outputs (DATA/choroid-ca4/census/groups.tsv, genes.tsv, sums.npz with per-group sums of raw counts over every Census
gene) are read by 01_census_pb.py. This step needs cellxgene_census (we used 1.18.0). Shards are restartable: chunk
files already written are skipped.
"""
import os
import re
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import CENSUS, CENSUS_VERSION

CAP = 200
CH = 5000
KEY = ["dataset_id", "tissue_general", "tissue", "cell_type", "donor_id", "assay", "suspension_type", "development_stage"]
OD = str(CENSUS)


def select(exp):
    cols = ["soma_joinid"] + KEY + ["raw_sum"]
    obs = exp.obs.read(value_filter="is_primary_data == True and disease == 'normal'", column_names=cols).concat().to_pandas()
    ec = obs[obs.cell_type.str.contains("endothel", case=False)
             & ~obs.cell_type.str.contains("corneal|endocardial", case=False)].copy()
    del obs
    for k in KEY:
        ec[k] = ec[k].astype(str)
    rng = np.random.default_rng(0)
    ec["r"] = rng.random(len(ec))
    ec = ec.sort_values("r")
    ec["rank"] = ec.groupby(KEY).cumcount()
    ec = ec[ec["rank"] < CAP].drop(columns=["r", "rank"])
    groups = ec.groupby(KEY).size().rename("n_cells").reset_index()
    groups["gid"] = np.arange(len(groups))
    ec = ec.merge(groups[KEY + ["gid"]], on=KEY)
    return ec.sort_values("soma_joinid"), groups


def pull(k, n):
    import cellxgene_census
    os.makedirs(OD, exist_ok=True)
    t0 = time.time()
    with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
        exp = census["census_data"]["homo_sapiens"]
        ec, groups = select(exp)
        var = exp.ms["RNA"].var.read(column_names=["soma_joinid", "feature_id", "feature_name"]).concat().to_pandas()
        ng = int(var.soma_joinid.max()) + 1
        G = len(groups)
        jid = ec.soma_joinid.values
        nch = (len(jid) + CH - 1) // CH
        print("cells", len(jid), "groups", G, "chunks", nch, "shard", k, "/", n, flush=True)
        if k == 0:
            groups.to_csv(os.path.join(OD, "groups.tsv"), sep="\t", index=False)
            var.to_csv(os.path.join(OD, "genes.tsv"), sep="\t", index=False)
            with open(os.path.join(OD, "NCHUNKS"), "w") as f:
                f.write(f"{nch}\t{len(jid)}\t{G}\t{CAP}\tec\t{CENSUS_VERSION}\t{CH}\n")
        gid_arr = ec.gid.values
        X = exp.ms["RNA"].X["raw"]
        for c in range(k, nch, n):
            fin = os.path.join(OD, f"chunk_{CH}_{c:04d}_sums.npz")
            if os.path.exists(fin):
                continue
            ids = jid[c * CH:(c + 1) * CH]
            tbl = X.read((ids, slice(None))).tables().concat()
            cj = tbl["soma_dim_0"].to_numpy()
            cells = np.searchsorted(jid, cj) - c * CH
            if not np.array_equal(jid[cells + c * CH], cj):
                raise RuntimeError("joinid mapping failed")
            vals = tbl["soma_data"].to_numpy().astype(np.float64)
            if len(vals) == 0:
                raise RuntimeError(f"no X data returned for chunk {c}")
            nc = len(ids)
            P = sp.csr_matrix((np.ones(nc), (gid_arr[c * CH:c * CH + nc], np.arange(nc))), shape=(G, nc))
            A = sp.csr_matrix((vals, (cells, tbl["soma_dim_1"].to_numpy())), shape=(nc, ng))
            tmp = fin.replace(".npz", ".tmp.npz")
            sp.save_npz(tmp, (P @ A).tocsr().astype(np.float32))
            os.replace(tmp, fin)
            print(f"chunk {c + 1}/{nch} t {round(time.time() - t0)} s", flush=True)


def merge():
    nch = int(open(os.path.join(OD, "NCHUNKS")).read().split("\t")[0])
    have = {int(m.group(1)) for f in os.listdir(OD) if (m := re.fullmatch(rf"chunk_{CH}_(\d{{4}})_sums\.npz", f))}
    missing = sorted(set(range(nch)) - have)
    if missing:
        raise RuntimeError(f"{len(missing)} of {nch} chunks missing, e.g. {missing[:5]}")
    acc = None
    for c in range(nch):
        m = sp.load_npz(os.path.join(OD, f"chunk_{CH}_{c:04d}_sums.npz")).astype(np.float64)
        acc = m if acc is None else acc + m
    sp.save_npz(os.path.join(OD, "sums.npz"), acc.tocsr().astype(np.float32))
    open(os.path.join(OD, "DONE"), "w").write(open(os.path.join(OD, "NCHUNKS")).read())
    print("merged", OD)


if __name__ == "__main__":
    if sys.argv[1] == "pull":
        pull(int(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1] == "merge":
        merge()
    else:
        raise ValueError(sys.argv[1])
