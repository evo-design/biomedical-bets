"""Per-donor pseudobulk raw counts of islet alpha, beta, and delta cells, all genes, from the CZ CELLxGENE Census.

    python 00_census_pull.py     # needs cellxgene_census 1.18; about 35 minutes; skipped if census/DONE exists

Census release 2025-11-08 (long-term support), primary data only (is_primary_data), cell types "pancreatic A cell",
"type B pancreatic cell", and "pancreatic D cell", in five human and four mouse datasets (listed in DATASETS below and
in the README). Cells are grouped by dataset x donor x cell type x disease x assay. For every group and gene the raw
counts are summed (S) and the cells with at least one count are counted (N).

Writes DATA/ntrk2-islet-reversal/census/<organism>_groups.tsv (one row per group, with its row index g and cell
count), <organism>_genes.tsv (Census var), and <organism>_pb.npz (S and N, groups x genes), then DONE.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import cellxgene_census
import tiledbsoma

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

VERSION = "2025-11-08"
OUT = DATA / "ntrk2-islet-reversal" / "census"
OUT.mkdir(parents=True, exist_ok=True)
DATASETS = {
    "homo_sapiens": [
        "3294d050-6eeb-4a00-b24c-71aacc9b777f",  # Tritschler et al. 2022, human islets
        "37b21763-7f0f-41ae-9001-60bad6e2841d",  # Human Pancreas Analysis Program (Fasolino et al. 2022)
        "b07e5164-baf6-43d2-bdba-5a249d0da879",  # Muraro et al. 2016 (CEL-seq2)
        "e51bae9a-c747-4b64-904a-4da7cda218ab",  # 48-donor integrated islet atlas
        "31f657dc-1875-4c4b-a5ca-ce63b3ef3a82",  # pancreas of the cell-type-harmonized Human Cell Atlas collection (Xu et al. 2023)
    ],
    "mus_musculus": [
        "48b37086-25f7-4ecd-be66-f5bb378e3aea",  # Tabula Muris Senis, droplet (10x)
        "49e4ffcc-5444-406d-bdee-577127404ba8",  # Hrovatin et al. 2023 mouse islet atlas
        "7b6bab5a-f9c4-4a56-9ed4-3b9079b14867",  # Cortada et al. 2024, mouse multi-organ study of cardiac injury (pancreas included)
        "98e5ea9f-16d6-47ec-a529-686e76515e39",  # Tabula Muris Senis, Smart-seq2 of FACS-sorted cells
    ],
}
CELL_TYPES = ["pancreatic A cell", "type B pancreatic cell", "pancreatic D cell"]
KEYS = ["dataset_id", "donor_id", "cell_type", "disease", "assay"]

if (OUT / "DONE").exists() and (OUT / "DONE").read_text().strip() == VERSION:
    print("census pull already done")
    raise SystemExit(0)

with cellxgene_census.open_soma(census_version=VERSION) as census:
    for org, ids in DATASETS.items():
        t0 = time.time()
        exp = census["census_data"][org]
        vf = f"dataset_id in {ids} and cell_type in {CELL_TYPES} and is_primary_data == True"
        with exp.axis_query(measurement_name="RNA", obs_query=tiledbsoma.AxisQuery(value_filter=vf)) as q:
            obs = q.obs(column_names=["soma_joinid"] + KEYS + ["development_stage", "sex"]).concat().to_pandas()
            var = q.var(column_names=["soma_joinid", "feature_id", "feature_name"]).concat().to_pandas()
            obs["g"] = obs.groupby(KEYS, observed=True).ngroup()
            grp = (obs.groupby(KEYS, observed=True).agg(cells=("soma_joinid", "size"), g=("g", "first"))
                   .reset_index().sort_values("g"))
            gmap = pd.Series(obs.g.values, index=obs.soma_joinid.values)
            vpos = pd.Series(np.arange(len(var)), index=var.soma_joinid.values)
            S = np.zeros((len(grp), len(var)), np.float64)
            N = np.zeros((len(grp), len(var)), np.int64)
            print(org, "cells", len(obs), "genes", len(var), "groups", len(grp), flush=True)
            n = 0
            for tbl in q.X("raw").tables():
                d0 = tbl["soma_dim_0"].to_numpy()
                d1 = tbl["soma_dim_1"].to_numpy()
                v = tbl["soma_data"].to_numpy()
                gi = gmap.reindex(d0).to_numpy()
                vi = vpos.reindex(d1).to_numpy()
                if np.isnan(gi.astype(float)).any() or np.isnan(vi.astype(float)).any():
                    raise SystemExit(f"{org}: matrix entries outside the queried cells or genes")
                np.add.at(S, (gi, vi), v)
                np.add.at(N, (gi, vi), (v > 0).astype(np.int64))
                n += len(v)
                print(org, "nonzero entries read", n, round(time.time() - t0), "s", flush=True)
        if n == 0:
            raise SystemExit(f"{org}: no counts returned")
        grp.to_csv(OUT / f"{org}_groups.tsv", sep="\t", index=False)
        var.to_csv(OUT / f"{org}_genes.tsv", sep="\t", index=False)
        np.savez_compressed(OUT / f"{org}_pb.npz", S=S, N=N)
        print(org, "done", round(time.time() - t0), "s", flush=True)

(OUT / "DONE").write_text(VERSION + "\n")
print("census pull done")
