"""Pull alveolar type 1 and type 2 cells of human and mouse from CZ CELLxGENE Census (release 2025-11-08).

  cells_<organism>.tsv.gz   one row per cell with raw counts of ROR1 and alveolar marker genes
  mouse_genes.tsv.gz        mouse: summed raw counts and cells detected for every gene, per dataset x condition x
                            stage x cell type (for the background of type 1 / type 2 reversals); the mouse read
                            covers every gene, the human read only the five genes

Needs cellxgene_census (1.18). Writes to $BB_DATA/ror1-alveolar-reversal/census/; a finished pull is kept (DONE).
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import IN, log

VERSION = "2025-11-08"
OUT = IN / "census"
OUT.mkdir(parents=True, exist_ok=True)
GENES = ["ROR1", "AGER", "RTKN2", "SFTPC", "LAMP3"]
CASE = {"homo_sapiens": str.upper, "mus_musculus": lambda g: g[0] + g[1:].lower()}
FILTER = "cell_type_ontology_term_id in ['CL:0002062', 'CL:0002063'] and is_primary_data == True"
OBS = ["dataset_id", "donor_id", "assay", "suspension_type", "cell_type", "tissue", "tissue_type", "tissue_general",
       "disease", "development_stage", "raw_sum"]

if (OUT / "DONE").exists() and (OUT / "DONE").read_text().strip() == VERSION:
    log("census pull already done")
    raise SystemExit(0)
import cellxgene_census  # noqa: E402  (needed only for a fresh pull; a finished pull is read from the cache)

with cellxgene_census.open_soma(census_version=VERSION) as census:
    ds = census["census_info"]["datasets"].read().concat().to_pandas()
    ds[["dataset_id", "collection_name", "collection_doi", "dataset_title"]].sort_values("dataset_id").to_csv(
        OUT / "datasets.tsv", sep="\t", index=False)
    for org, f in CASE.items():
        genes = [f(g) for g in GENES]
        # human: the five genes only; mouse: every gene, so that one read also gives the per-group sums below
        vf = f"feature_name in {genes}" if org == "homo_sapiens" else None
        ad = cellxgene_census.get_anndata(census, organism=org, obs_value_filter=FILTER, var_value_filter=vf,
                                          obs_column_names=OBS)
        log(org, ad.shape)
        X = ad.X.tocsc() if sp.issparse(ad.X) else sp.csc_matrix(ad.X)
        names = list(ad.var.feature_name.astype(str))
        obs = ad.obs[OBS].reset_index(drop=True).copy()
        for g in GENES:
            if names.count(f(g)) != 1:
                raise SystemExit(f"{org}: {f(g)} found {names.count(f(g))} times in Census var")
            obs[g] = np.asarray(X[:, names.index(f(g))].todense()).ravel().astype(int)
        for c in OBS:
            if c != "raw_sum":
                obs[c] = obs[c].astype(str)
        obs["raw_sum"] = obs["raw_sum"].round().astype(np.int64)
        if org == "mus_musculus":
            # every gene, summed per dataset x condition x stage x cell type
            Xr = X.tocsr()
            key = obs.dataset_id + "|" + obs.disease + "|" + obs.development_stage + "|" + obs.cell_type
            cols = {}
            for k in sorted(key.unique()):
                idx = np.flatnonzero(key.values == k)
                sub = Xr[idx]
                cols[k + "|counts"] = np.asarray(sub.sum(axis=0)).ravel().round().astype(np.int64)
                cols[k + "|detected"] = np.asarray((sub > 0).sum(axis=0)).ravel().astype(np.int64)
                cols[k + "|umis"] = np.repeat(int(obs.raw_sum.values[idx].sum()), X.shape[1])
                cols[k + "|cells"] = np.repeat(len(idx), X.shape[1])
            tab = pd.DataFrame(cols)
            tab.insert(0, "gene", names)
            tab.to_csv(OUT / "mouse_genes.tsv.gz", sep="\t", index=False)
            del Xr, tab
        obs = obs.sort_values(["dataset_id", "assay", "donor_id", "cell_type", "raw_sum"] + GENES)
        obs.to_csv(OUT / f"cells_{org}.tsv.gz", sep="\t", index=False)
        del ad, X, obs
(OUT / "DONE").write_text(VERSION + "\n")
log("done", OUT)
