#!/usr/bin/env python3
"""Provenance step (run once, not part of run_all.sh): write cellxgene_datasets.tsv and census_tissue_general.tsv.

Needs the cellxgene_census package and network access (set BB_CENSUS_PYTHON to an interpreter that has it).

1. Reads the cell metadata of every primary human cell in the CELLxGENE Census release 2025-11-08 (columns
   dataset_id, tissue_ontology_term_id, tissue_general) and writes the release's tissue -> tissue_general mapping
   (census_tissue_general.tsv). The analysis groups cells by this coarse tissue, as the Census does.
2. Keeps the datasets of that release that have primary human cells and whose source h5ad is in our local copy of
   the Census 2023-12-15 source files (SNAPSHOT_DIR, files named <dataset_id>.h5ad). For each, the public download URL
   is a file with exactly the byte count of the local copy: the Census source h5ad of release 2023-12-15, 2023-07-25
   or 2023-05-15, or else the published Discover version of that size (CELLxGENE curation API).

    $BB_CENSUS_PYTHON 00_provenance.py SNAPSHOT_DIR
"""
import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd
import cellxgene_census

HERE = Path(__file__).resolve().parent
SNAP = Path(sys.argv[1])
VER = "2025-11-08"
API = "https://api.cellxgene.cziscience.com/curation/v1"
CENSUS = "https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/{}/h5ads/{}.h5ad"
RELEASES = ["2023-12-15", "2023-07-25", "2023-05-15"]

t0 = time.time()
with cellxgene_census.open_soma(census_version=VER) as census:
    hs = census["census_data"]["homo_sapiens"]
    obs = hs.obs.read(value_filter="is_primary_data == True",
                      column_names=["dataset_id", "tissue_ontology_term_id", "tissue_general"]).concat().to_pandas()
    dsets = census["census_info"]["datasets"].read().concat().to_pandas()
print(f"Census {VER}: {len(obs)} primary human cells read in {time.time() - t0:.0f} s", flush=True)
for c in obs.columns:
    obs[c] = obs[c].astype(str)
tg = obs.groupby(["tissue_ontology_term_id", "tissue_general"], observed=True).size().rename("n_cells").reset_index()
dup = tg.tissue_ontology_term_id.value_counts()
if (dup > 1).any():
    raise RuntimeError(f"tissue terms with several tissue_general values: {dup[dup > 1].index.tolist()}")
tg.sort_values("tissue_ontology_term_id").to_csv(HERE / "census_tissue_general.tsv", sep="\t", index=False)
print("tissue terms", len(tg), "tissue_general values", tg.tissue_general.nunique(), flush=True)

with_primary = set(obs.dataset_id.unique())
local = {p.stem for p in SNAP.glob("*.h5ad")}
keep = sorted(with_primary & local)
print(f"datasets with primary human cells in {VER}: {len(with_primary)}; local h5ads: {len(local)}; both: {len(keep)}",
      flush=True)


def head_size(url):
    for i in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=120) as r:
                return int(r.headers["Content-Length"])
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
            print(f"retry {i + 1} {url}: {e}", flush=True)
        except Exception as e:  # transient network errors: retry, then fail loudly
            print(f"retry {i + 1} {url}: {e}", flush=True)
        time.sleep(5)
    raise RuntimeError(f"HEAD failed: {url}")


def get_json(url):
    for i in range(5):
        try:
            with urllib.request.urlopen(url, timeout=600) as r:
                return json.load(r)
        except Exception as e:
            print(f"retry {i + 1} {url}: {e}", flush=True)
            time.sleep(5)
    raise RuntimeError(f"GET failed: {url}")


D = dsets.set_index("dataset_id")
rows = []
for ds in keep:
    size = os.path.getsize(SNAP / f"{ds}.h5ad")
    url = src = None
    for rel in RELEASES:
        if head_size(CENSUS.format(rel, ds)) == size:
            url, src = CENSUS.format(rel, ds), f"Census {rel} source h5ad"
            break
    if url is None:
        versions = get_json(f"{API}/datasets/{ds}/versions")
        hits = [(v, a) for v in versions for a in v["assets"] if a["filetype"] == "H5AD" and a["filesize"] == size]
        if not hits:
            raise RuntimeError(f"{ds}: no public h5ad of {size} bytes")
        url, src = hits[0][1]["url"], f"Discover version published {hits[0][0]['published_at'][:10]}"
    rows.append({"dataset_id": ds, "h5ad_bytes": size, "url": url, "source": src,
                 "dataset_title": D.loc[ds, "dataset_title"], "collection_name": D.loc[ds, "collection_name"],
                 "collection_doi": D.loc[ds, "collection_doi"]})
M = pd.DataFrame(rows).sort_values("dataset_id")
M.to_csv(HERE / "cellxgene_datasets.tsv", sep="\t", index=False)
print(M.source.value_counts().to_string())
print("datasets", len(M), "total GB", round(M.h5ad_bytes.sum() / 1e9, 1))
