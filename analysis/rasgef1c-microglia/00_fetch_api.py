"""Download and cache the web-API inputs of the rasgef1c-microglia analysis (raw responses, untouched).

    python -I 00_fetch_api.py OUT_DIR

1. Snaptron srav3h (recount3 SRA junctions; https://snaptron.cs.jhu.edu/srav3h): sample metadata for three study-title
   searches (microglia, GPBAR1, SREBP), which return the seven studies used here, and the junctions that overlap each
   gene of GENES (only junctions seen in more than 10 samples, as in the server's samples_count filter).
2. Ensembl REST: GRCh38 gene coordinates and strand for GENES.
3. GTEx portal API v2: single-tissue eQTLs of release v10 for the Alzheimer's risk variant rs113706587
   (chr5_180201150_G_A_b38).
4. GWAS Catalog REST API v2: published associations of rs113706587 (effect allele, odds ratio, P value).
Responses already cached (non-empty) are not fetched again. Network errors are retried, then raised.
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
SNAP = "https://snaptron.cs.jhu.edu/srav3h"
GENES = ["RASGEF1C", "TREM2", "CD33", "P2RY12", "CX3CR1", "GAPDH", "RPL13A"]
SAMPLE_QUERIES = ["microglia", "GPBAR1", "SREBP"]
VARIANT = "chr5_180201150_G_A_b38"


def get(url, path, tries=6):
    if os.path.exists(path) and os.path.getsize(path) > 100:
        print("present:", path)
        return open(path).read()
    last = None
    for i in range(tries):
        req = urllib.request.Request(url, headers={"User-Agent": "biomedical-bets-analysis/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=600) as r:
                txt = r.read().decode()
        except OSError as e:  # network errors only: retried, then raised
            last = e
            print(f"WARNING: attempt {i + 1} failed for {url[:120]}: {e}", flush=True)
            time.sleep(20)
            continue
        if txt.startswith("Traceback") or len(txt) < 100:
            raise SystemExit(f"ERROR: bad response from {url[:150]}:\n{txt[:600]}")
        tmp = path + ".part"
        with open(tmp, "w") as f:
            f.write(txt)
        os.replace(tmp, path)
        print("fetched:", path, len(txt), "bytes", flush=True)
        return txt
    raise SystemExit(f"ERROR: all attempts failed for {url[:150]}: {last}")


coords = {}
for g in GENES:
    txt = get(f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json",
              os.path.join(OUT, f"ensembl_{g}.json"))
    d = json.loads(txt)
    coords[g] = (f"chr{d['seq_region_name']}", int(d["start"]), int(d["end"]))

for q in SAMPLE_QUERIES:
    get(f"{SNAP}/samples?sfilter={urllib.parse.quote('study_title:' + q)}", os.path.join(OUT, f"snaptron_samples_{q}.tsv"))

for g in GENES:
    ch, st, en = coords[g]
    get(f"{SNAP}/snaptron?regions={ch}:{st}-{en}&rfilter=samples_count>:10", os.path.join(OUT, f"snaptron_junc_{g}.tsv"))

get(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?variantId={VARIANT}&datasetId=gtex_v10&itemsPerPage=250",
    os.path.join(OUT, "gtex_v10_eqtl_rs113706587.json"))
get("https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=rs113706587&size=100",
    os.path.join(OUT, "gwas_catalog_rs113706587.json"))
print("00_fetch_api.py: done")
