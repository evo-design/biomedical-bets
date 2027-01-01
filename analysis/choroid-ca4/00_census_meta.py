"""Census metadata used to clean and annotate the endothelial pull (a cached download step).

Writes to DATA/choroid-ca4/census/:
  nontissue_dataset_donor.tsv  every (dataset, donor) pair with any primary cell whose tissue_type is not "tissue"
                               (organoids, cell culture); 01_census_pb.py drops these pairs from every reference
  nontissue_keys.tsv           the same cells counted by tissue, cell type and suspension (for reference; not read downstream)
  datasets.tsv                 the Census datasets table (collection names and titles)
Census release 2025-11-08. Needs cellxgene_census (we used 1.18.0).
"""
import cellxgene_census

from common import CENSUS, CENSUS_VERSION

CENSUS.mkdir(parents=True, exist_ok=True)
with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as c:
    obs = c["census_data"]["homo_sapiens"].obs.read(
        value_filter="is_primary_data == True and tissue_type != 'tissue'",
        column_names=["dataset_id", "donor_id", "tissue", "cell_type", "tissue_type", "suspension_type"]).concat().to_pandas()
    ds = c["census_info"]["datasets"].read().concat().to_pandas()
if obs.empty:
    raise SystemExit("no non-tissue cells returned; check the query")
for col in obs.columns:
    obs[col] = obs[col].astype(str)
keys = obs.groupby(["dataset_id", "donor_id", "tissue", "cell_type", "tissue_type", "suspension_type"]).size()
keys.reset_index(name="n_cells").to_csv(CENSUS / "nontissue_keys.tsv", sep="\t", index=False)
pairs = obs.groupby(["dataset_id", "donor_id", "tissue_type"]).size().reset_index(name="n_cells")
pairs.to_csv(CENSUS / "nontissue_dataset_donor.tsv", sep="\t", index=False)
ds.to_csv(CENSUS / "datasets.tsv", sep="\t", index=False)
print("non-tissue cells", len(obs), "dataset-donor pairs", len(pairs), "datasets", len(ds))
