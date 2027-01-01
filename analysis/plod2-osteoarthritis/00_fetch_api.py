"""Pull the web-API inputs of plod2-osteoarthritis into DL (cached: existing files are kept).

    python3 -I analysis/plod2-osteoarthritis/00_fetch_api.py <DL>

Genebass (UK Biobank exomes, 394,841 people; https://genebass.org): phenotype list, the PLOD2 phenome-wide pLoF burden
results, and the PLOD2 gene-level quality-control record, which carries the cumulative allele frequency (CAF) of each
variant mask. GWAS Catalog REST API v2: published associations of two common PLOD2 variants with
circulating PLOD2. The Genebass server returns intermittent HTTP 500 errors, so each call is retried with back-off;
a call that still fails stops the pipeline.
"""
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

DL = Path(sys.argv[1])
UA = {"User-Agent": "Mozilla/5.0 (biomedical-bets analysis)"}
PLOD2 = "ENSG00000152952"


def fetch(url, dest, tries=8):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for a in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
                data = r.read()
            if data[:2] == b"\x1f\x8b":
                data = gzip.decompress(data)
            json.loads(data)  # must be JSON
            dest.write_bytes(data)
            print("got ", url, "->", dest)
            return
        except Exception as e:  # noqa: BLE001 - logged and retried, then re-raised
            last = e
            print(f"WARNING attempt {a + 1}/{tries} failed for {url}: {e}", file=sys.stderr, flush=True)
            time.sleep(min(120, 10 * (a + 1)))
    raise RuntimeError(f"giving up on {url}: {last}")


GB = "https://main.genebass.org/api"
fetch(f"{GB}/phenotypes", DL / "genebass" / "phenotypes.json")
fetch(f"{GB}/phewas/{PLOD2}?burdenSet=pLoF", DL / "genebass" / "plod2_phewas_pLoF.json")
fetch(f"{GB}/gene/{PLOD2}/gene-analysis-qc", DL / "genebass" / "plod2_gene_analysis_qc.json")

GC = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"
for rs in ("rs6801418", "rs1707473"):
    fetch(f"{GC}?rs_id={rs}&size=100", DL / "gwas_catalog" / f"{rs}.json")
print("00_fetch_api.py done")
