"""Pull cardiomyocytes of human and mouse heart from CZ CELLxGENE Census (release 2025-11-08) with raw counts of
ATP2B1, ATP2B4, MYH6, and MYH7, and save one row per cell (cell metadata and the four counts).

Needs cellxgene_census (1.18). Writes $BB_DATA/pmca4-human-heart/census/{cells_<organism>.tsv.gz,datasets.tsv,DONE}.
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
OUT = DATA / "pmca4-human-heart" / "census"
OUT.mkdir(parents=True, exist_ok=True)
CM = ["cardiac muscle cell", "cardiomyocyte", "regular atrial cardiac myocyte", "regular ventricular cardiac myocyte",
      "ventricular cardiac muscle cell", "atrial cardiac muscle cell"]
GENES = ["ATP2B1", "ATP2B4", "MYH6", "MYH7"]
CASE = {"homo_sapiens": str.upper, "mus_musculus": lambda g: g[0] + g[1:].lower()}
FILTER = f"tissue_general == 'heart' and cell_type in {CM} and is_primary_data == True"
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
