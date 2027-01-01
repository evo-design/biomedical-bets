"""Pull alveolar type 1 and type 2 cells of human and mouse from CZ CELLxGENE Census (release 2025-11-08), with raw
counts of FOLR1 and alveolar marker genes, one row per cell.

Needs cellxgene_census (1.18). Writes $BB_DATA/folr1-mouse-alveoli/census/{cells_<organism>.tsv.gz,datasets.tsv,DONE};
a finished pull is kept, so re-runs read the cached tables.
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import IN, log

VERSION = "2025-11-08"
OUT = IN / "census"
OUT.mkdir(parents=True, exist_ok=True)
GENES = ["FOLR1", "AGER", "RTKN2", "SFTPC", "LAMP3"]
CASE = {"homo_sapiens": str.upper, "mus_musculus": lambda g: g[0] + g[1:].lower()}
FILTER = "cell_type_ontology_term_id in ['CL:0002062', 'CL:0002063'] and is_primary_data == True"
OBS = ["dataset_id", "donor_id", "assay", "suspension_type", "cell_type", "tissue", "tissue_type", "tissue_general",
       "disease", "development_stage", "raw_sum"]

if (OUT / "DONE").exists() and (OUT / "DONE").read_text().strip() == VERSION:
    log("census pull already done")
    raise SystemExit(0)
import cellxgene_census  # noqa: E402  (needed only for a fresh pull)

with cellxgene_census.open_soma(census_version=VERSION) as census:
    ds = census["census_info"]["datasets"].read().concat().to_pandas()
    ds[["dataset_id", "collection_name", "collection_doi", "dataset_title"]].sort_values("dataset_id").to_csv(
        OUT / "datasets.tsv", sep="\t", index=False)
    for org, f in CASE.items():
        genes = [f(g) for g in GENES]
        ad = cellxgene_census.get_anndata(census, organism=org, obs_value_filter=FILTER,
                                          var_value_filter=f"feature_name in {genes}", obs_column_names=OBS)
        log(org, ad.shape)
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
        obs["raw_sum"] = obs["raw_sum"].round().astype(np.int64)
        obs = obs.sort_values(["dataset_id", "assay", "donor_id", "cell_type", "raw_sum"] + GENES)
        obs.to_csv(OUT / f"cells_{org}.tsv.gz", sep="\t", index=False)
        del ad, X, obs
(OUT / "DONE").write_text(VERSION + "\n")
log("done", OUT)
