"""Query the CZ CELLxGENE Discover gene expression service (WMG API v2) and cache the responses.

    python3 analysis/soluble-st2-endothelium/fetch_cellxgene.py <output folder>

Each query asks for normal tissue (PATO:0000461) of one organism, with no other filter except, for the single-dataset
queries, the dataset id. The service returns, for every tissue and cell type, the number of cells and the number with at
least one read of each gene ('n', 'pc'). Existing files are kept, so a second run sends no queries. The service reflects
the current CELLxGENE corpus; the cached responses used here carry snapshot id 1762972271 in their 'snapshot_id'
field (both organisms).
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

URL = "https://api.cellxgene.cziscience.com/wmg/v2/query"
GENES = {
    "human": ("NCBITaxon:9606", ["ENSG00000115602", "ENSG00000115604", "ENSG00000261371", "ENSG00000179776",
                                 "ENSG00000136160", "ENSG00000164120", "ENSG00000134817", "ENSG00000163751",
                                 "ENSG00000157404", "ENSG00000107485", "ENSG00000167434"]),
    "mouse": ("NCBITaxon:10090", ["ENSMUSG00000026069", "ENSMUSG00000026070", "ENSMUSG00000020717", "ENSMUSG00000031871",
                                  "ENSMUSG00000022122", "ENSMUSG00000031613", "ENSMUSG00000044338", "ENSMUSG00000001865",
                                  "ENSMUSG00000005672", "ENSMUSG00000015619", "ENSMUSG00000000805"]),
}
# single datasets (CELLxGENE dataset ids): human lung, human kidney, mouse lung and kidney
DATASETS = {
    "human": ["53d208b0-2cfd-4366-9866-c3c6114081bc",   # Tabula Sapiens, all cells
              "eb499fd8-7000-419f-8854-926b9b61b11f",   # Human CellCards multi-study CellRef 1.0 (LungMAP)
              "8c42cfd0-0b0a-46d5-910c-fc833d83c45e",   # Krasnow lab Human Lung Cell Atlas, 10x
              "9ea768a2-87ab-46b6-a73d-c4e915f25af3",   # mature kidney dataset (full)
              "dea717d4-7bc0-4e46-950f-fd7e1cc8df7d",   # single-cell RNA-seq of the adult human kidney, v1.5
              "0bae7ebf-eb54-46a6-be9a-3461cecefa4c",   # living donor kidney
              "0b4a15a7-4e9e-4555-9733-2423e5c66469"],  # normal adult kidney tissue
    "mouse": ["48b37086-25f7-4ecd-be66-f5bb378e3aea",   # Tabula Muris Senis, 10x, all
              "047d57f2-4d14-45de-aa98-336c6f583750",   # developmental single-cell atlas of the murine lung
              "42bb7f78-cef8-4b0d-9bba-50037d64d8c1"],  # healthy mouse kidney atlas
}


def query(organism, genes, dataset_ids):
    body = {"filter": {"dataset_ids": dataset_ids, "development_stage_ontology_term_ids": [],
                       "disease_ontology_term_ids": ["PATO:0000461"], "gene_ontology_term_ids": genes,
                       "organism_ontology_term_id": organism, "self_reported_ethnicity_ontology_term_ids": [],
                       "sex_ontology_term_ids": [], "publication_citations": []}, "is_rollup": True}
    req = urllib.request.Request(URL, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"})
    last = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.load(r)
        except Exception as e:  # network hiccup: retry, then fail loudly
            last = e
            print(f"retry {attempt}: {e}", file=sys.stderr)
            time.sleep(10 * 2 ** attempt)
    raise RuntimeError(f"CELLxGENE query failed: {last}")


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for sp, (org, genes) in GENES.items():
        jobs = [(out / f"wmg_{sp}_all.json", [])] + [(out / f"wmg_{sp}_{d}.json", [d]) for d in DATASETS[sp]]
        for path, ds in jobs:
            if path.exists() and path.stat().st_size > 0:
                print(f"have {path}")
                continue
            print(f"query {path.name}")
            d = query(org, genes, ds)
            path.write_text(json.dumps(d))
            time.sleep(2)


if __name__ == "__main__":
    main(sys.argv[1])
