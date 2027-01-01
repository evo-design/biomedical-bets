#!/usr/bin/env python3
"""Provenance step (run once, not part of run_all.sh): write cellxgene_datasets.tsv from the obs scan.

A dataset is kept if it has at least one primary human tissue cell that is either (a) from the brain, spinal cord or
another part of the central nervous system (Uberon), from an adult donor, with disease "normal", or (b) from a
glioma (disease label containing glioblastoma, glioma, astrocytoma or oligodendroglioma). For each kept dataset the
public download URL is a file with exactly the byte count of the local copy that was analysed: the CELLxGENE Census
source h5ad of release 2023-12-15, 2023-07-25 or 2023-05-15, or else the matching published version listed by the
CELLxGENE curation API. Collection names and assays come from the curation API; datasets that CELLxGENE has since
withdrawn, and datasets whose only assays measure chromatin or DNA methylation (no RNA), are dropped and logged.

    python 00_select_datasets.py SNAPSHOT_DIR   # reads DATA/dll3-opcs/obs_scan/*.parquet and DATA/dll3-opcs/obo/
"""
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA  # noqa: E402
from onto import Ontology, tissue_class, is_adult  # noqa: E402

HERE = Path(__file__).resolve().parent
SCAN = DATA / "dll3-opcs" / "obs_scan"
OBO = DATA / "dll3-opcs" / "obo"
API = "https://api.cellxgene.cziscience.com/curation/v1"
SNAP = Path(sys.argv[1]) if len(sys.argv) > 1 else None  # local copy of the h5ads, to match file versions by size
GLIOMA = "glioblastoma|glioma|astrocytoma|oligodendroglioma"

files = sorted(SCAN.glob("*.parquet"))
if not files:
    raise SystemExit(f"no scan files in {SCAN}")
S = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
print("datasets scanned", S.dataset_id.nunique(), flush=True)
tok = S.tissue_type.eq("tissue") | (S.tissue_type.eq("NA") & ~S.tissue_ontology_term_id.str.contains(r"\(", regex=True))
S = S[(S.organism_ontology_term_id == "NCBITaxon:9606") & (S.is_primary_data == "True") & tok].copy()
ub = Ontology(OBO / "uberon-basic.obo", rels=("is_a", "part_of"))
tc = {t: tissue_class(ub, t) for t in S.tissue_ontology_term_id.unique()}
S["cns"] = S.tissue_ontology_term_id.map(tc)
S["adult"] = S.development_stage.map({s: is_adult(s) for s in S.development_stage.unique()})
S["a"] = (S.cns != "") & S.adult & (S.disease == "normal")
S["g"] = S.disease.str.contains(GLIOMA, case=False)
per = S.groupby("dataset_id").apply(lambda x: pd.Series({
    "n_cns_adult_normal": int(x.n_cells[x.a].sum()), "n_glioma": int(x.n_cells[x.g].sum())}), include_groups=False)
keep = per[(per.n_cns_adult_normal > 0) | (per.n_glioma > 0)].reset_index()
print("datasets kept", len(keep), flush=True)
# CNS tissue terms seen, for the record
terms = S[S.cns != ""].groupby(["tissue_ontology_term_id", "tissue", "cns"]).n_cells.sum().reset_index()
terms.sort_values(["cns", "tissue_ontology_term_id"]).to_csv(HERE / "cellxgene_cns_tissues.tsv", sep="\t",
                                                             index=False)


class Withdrawn(Exception):
    pass


def get_json(url):
    """GET a JSON document, cached under DATA/dll3-opcs/cxg_api/ so that reruns do not refetch."""
    cache = DATA / "dll3-opcs" / "cxg_api" / (url.split("/curation/v1/")[1].replace("/", "_") + ".json")
    if cache.exists():
        return json.load(open(cache))
    for i in range(5):
        try:
            with urllib.request.urlopen(url, timeout=600) as r:
                d = json.load(r)
            cache.parent.mkdir(parents=True, exist_ok=True)
            json.dump(d, open(cache, "w"))
            return d
        except urllib.error.HTTPError as e:
            if e.code == 410:
                raise Withdrawn(url)
            print(f"retry {i + 1} {url}: {e}", flush=True)
            time.sleep(5)
        except Exception as e:  # retry transient network errors, then fail loudly
            print(f"retry {i + 1} {url}: {e}", flush=True)
            time.sleep(5)
    raise RuntimeError(f"failed: {url}")


CENSUS = "https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/{}/h5ads/{}.h5ad"
RELEASES = ["2023-12-15", "2023-07-25", "2023-05-15"]


def head_size(url):
    try:
        with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=120) as r:
            return int(r.headers["Content-Length"])
    except urllib.error.HTTPError as e:
        if e.code in (403, 404):
            return None
        raise


# dataset -> collection, for every dataset currently public (withdrawn datasets are absent)
colls = get_json(f"{API}/collections")
ds2coll = {d["dataset_id"]: c for c in colls for d in c["datasets"]}
NON_RNA = re.compile(r"ATAC|snmC-Seq|snm3C", re.I)  # chromatin or DNA methylation only, no RNA counts
rows = []
for ds in keep.dataset_id:
    if ds not in ds2coll:
        print(f"WARNING {ds}: no longer public on CELLxGENE Discover; dropped", flush=True)
        continue
    c = ds2coll[ds]
    assays = [a["label"] for d in c["datasets"] if d["dataset_id"] == ds for a in d["assay"]]
    if all(NON_RNA.search(a) for a in assays):
        print(f"WARNING {ds}: no RNA assay ({', '.join(assays)}); dropped", flush=True)
        continue
    size = os.path.getsize(SNAP / f"{ds}.h5ad")
    url = None
    for rel in RELEASES:  # Census source copies of the files, where the byte count matches ours
        if head_size(CENSUS.format(rel, ds)) == size:
            url, src = CENSUS.format(rel, ds), f"Census {rel} source h5ad"
            break
    if url is None:  # otherwise the published Discover version of exactly this size
        versions = get_json(f"{API}/datasets/{ds}/versions")
        hits = [(v, a) for v in versions for a in v["assets"] if a["filetype"] == "H5AD" and a["filesize"] == size]
        if not hits:
            raise RuntimeError(f"{ds}: no published version with an h5ad of {size} bytes")
        url, src = hits[0][1]["url"], f"Discover version published {hits[0][0]['published_at'][:10]}"
    rows.append({"dataset_id": ds, "h5ad_bytes": size, "url": url, "source": src, "collection_id": c["collection_id"],
                 "collection_name": c["name"], "collection_doi": c.get("doi") or ""})
M = pd.DataFrame(rows).merge(keep, on="dataset_id")
M.sort_values("dataset_id").to_csv(HERE / "cellxgene_datasets.tsv", sep="\t", index=False)
print(M.groupby("collection_name").agg(n=("dataset_id", "size"), gb=("h5ad_bytes", lambda x: x.sum() / 1e9)).to_string())
print("total GB", M.h5ad_bytes.sum() / 1e9)
