"""Pull hepatocytes of human and mouse liver from CZ CELLxGENE Census (release 2025-11-08) with raw counts of
ACVR1, BMPR1A, BMPR1B, PRKAB1, and PRKAB2, and save one row per cell (cell metadata and the five counts).

Needs cellxgene_census (1.18). Writes $BB_DATA/alk2-hepatocyte-ratio/census/{cells_<organism>.tsv.gz,datasets.tsv,DONE}.
"""
import os
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
import cellxgene_census

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "shared"))
from paths import DATA  # noqa: E402

VERSION = "2025-11-08"
OUT = DATA / "alk2-hepatocyte-ratio" / "census"
OUT.mkdir(parents=True, exist_ok=True)
GENES = ["ACVR1", "BMPR1A", "BMPR1B", "PRKAB1", "PRKAB2"]
CASE = {"homo_sapiens": str.upper, "mus_musculus": lambda g: g[0] + g[1:].lower()}
FILTER = "tissue_general == 'liver' and cell_type == 'hepatocyte' and is_primary_data == True"
OBS = ["dataset_id", "assay", "suspension_type", "cell_type", "tissue", "donor_id", "raw_sum", "development_stage",
       "disease"]

with cellxgene_census.open_soma(census_version=VERSION) as census:
    ds = census["census_info"]["datasets"].read().concat().to_pandas()
    ds[["dataset_id", "collection_name", "dataset_title"]].sort_values("dataset_id").to_csv(
        OUT / "datasets.tsv", sep="\t", index=False)
    for org, f in CASE.items():
        genes = [f(g) for g in GENES]
        ad = cellxgene_census.get_anndata(census, organism=org, obs_value_filter=FILTER,
                                          var_value_filter=f"feature_name in {genes}", obs_column_names=OBS)
        print(org, ad.shape, flush=True)
        X = ad.X.tocsc() if sp.issparse(ad.X) else sp.csc_matrix(ad.X)
        names = list(ad.var.feature_name)
        obs = ad.obs[OBS].reset_index(drop=True).copy()
        for g in GENES:
            if f(g) not in names:
                raise SystemExit(f"{org}: {f(g)} missing from Census var")
            obs[g] = np.asarray(X[:, names.index(f(g))].todense()).ravel().astype(int)
        for c in OBS:
            if c != "raw_sum":
                obs[c] = obs[c].astype(str)
        obs = obs.sort_values(["dataset_id", "assay", "suspension_type", "donor_id", "cell_type", "raw_sum"] + GENES)
        obs.to_csv(OUT / f"cells_{org}.tsv.gz", sep="\t", index=False)
(OUT / "DONE").write_text(VERSION + "\n")
print("done", OUT)
