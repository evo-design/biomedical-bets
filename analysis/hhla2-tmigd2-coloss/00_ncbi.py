"""Download NCBI RefSeq protein summaries for HHLA2 and TMIGD2 in sixteen mammals and human (E-utilities).

For each species in common.NCBI_SPECIES and each gene, searches the protein database with
    <GENE>[gene] AND "<species>"[orgn] AND refseq[filter]
and stores the esearch and esummary JSON under DATA/ncbi/<Genus_species>__<GENE>.json (one file per query; existing
files are kept, so a second run downloads nothing). Called by fetch_data.sh. RefSeq changes over time; the files used
here were downloaded on December 27, 2026.
"""
import json
import time
import urllib.parse
import urllib.request

from common import NCBI, NCBI_SPECIES

EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
NCBI.mkdir(parents=True, exist_ok=True)


def get(endpoint, params):
    url = EU + endpoint + "?" + urllib.parse.urlencode(params)
    for attempt in range(6):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.load(r)
        except OSError as e:  # network errors are retried, then raised
            print(f"retry {attempt} {endpoint}: {e}")
            time.sleep(3 * 2 ** attempt)
    raise RuntimeError(f"E-utilities failed: {url}")


for sp in NCBI_SPECIES:
    for gene in ("HHLA2", "TMIGD2"):
        out = NCBI / f"{sp.replace(' ', '_')}__{gene}.json"
        if out.exists() and out.stat().st_size > 0:
            continue
        term = f'{gene}[gene] AND "{sp}"[orgn] AND refseq[filter]'
        es = get("esearch.fcgi", {"db": "protein", "term": term, "retmode": "json", "retmax": 100})
        ids = es["esearchresult"]["idlist"]
        time.sleep(0.5)
        sm = {}
        if ids:
            sm = get("esummary.fcgi", {"db": "protein", "id": ",".join(ids), "retmode": "json"})
            time.sleep(0.5)
        json.dump({"species": sp, "gene": gene, "term": term, "esearch": es, "esummary": sm}, open(out, "w"), indent=1)
        print(f"{sp}\t{gene}\t{len(ids)} records")
