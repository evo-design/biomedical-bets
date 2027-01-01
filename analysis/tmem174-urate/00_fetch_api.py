"""Pull the web-API inputs of tmem174-urate into DL (cached: existing files are kept).

    python3 -I analysis/tmem174-urate/00_fetch_api.py <DL>

- Genebass (UK Biobank exomes, 394,841 people; https://genebass.org): phenome-wide TMEM174 burden results for the pLoF
  and missense|LC masks, and the phenotype list.
- Ensembl REST (GRCh38): Variant Effect Predictor annotation of chr5:73173611 C>T (T123I) and chr5:73173658 T>A (Y139N),
  the canonical TMEM174 transcript, and the coordinates of the neighbouring gene TMEM171.
- NHGRI-EBI GWAS Catalog REST API v2: published associations of rs199655211 (T123I), rs540236234 (Y139N) and rs662962.
- gnomAD GraphQL API (release 4): allele counts by genetic ancestry group for the two missense variants.
Each call is retried with back-off; a call that still fails stops the pipeline.
"""
import gzip
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

DL = Path(sys.argv[1])
UA = {"User-Agent": "Mozilla/5.0 (biomedical-bets analysis)", "Content-Type": "application/json"}
GB = "https://main.genebass.org/api"
ENS = "https://rest.ensembl.org"
GWC = "https://www.ebi.ac.uk/gwas/rest/api/v2"
GNOMAD = "https://gnomad.broadinstitute.org/api"
TMEM174 = "ENSG00000164325"
VARIANTS = {"T123I": ("5", 73173611, "C", "T"), "Y139N": ("5", 73173658, "T", "A")}


def fetch(url, dest, body=None, tries=8):
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for a in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA, data=None if body is None else json.dumps(body).encode())
            with urllib.request.urlopen(req, timeout=300) as r:
                data = r.read()
            if data[:2] == b"\x1f\x8b":
                data = gzip.decompress(data)
            parsed = json.loads(data)
            if isinstance(parsed, dict) and parsed.get("errors"):
                raise RuntimeError(f"API error: {parsed['errors']}")
            dest.write_bytes(data)
            print("got ", url, "->", dest)
            return
        except Exception as e:  # noqa: BLE001 - logged and retried, then re-raised
            last = e
            print(f"WARNING attempt {a + 1}/{tries} failed for {url}: {e}", file=sys.stderr, flush=True)
            time.sleep(min(120, 10 * (a + 1)))
    raise RuntimeError(f"giving up on {url}: {last}")


fetch(f"{GB}/phenotypes", "genebass/phenotypes.json")
for mask, tag in (("pLoF", "pLoF"), ("missense|LC", "missenseLC")):
    fetch(f"{GB}/phewas/{TMEM174}?burdenSet={urllib.parse.quote(mask)}", f"genebass/tmem174_phewas_{tag}.json")

for name, (c, p, r, a) in VARIANTS.items():
    fetch(f"{ENS}/vep/human/region/{c}:{p}-{p}:1/{a}?canonical=1&numbers=1&hgvs=1&mane=1", f"ensembl/vep_{name}.json")
vep = json.loads((DL / "ensembl/vep_T123I.json").read_text())
tx = [t for t in vep[0]["transcript_consequences"] if t.get("gene_symbol") == "TMEM174" and t.get("canonical")]
if len(tx) != 1:
    raise SystemExit(f"ERROR: expected one canonical TMEM174 transcript in the VEP output, found {len(tx)}")
fetch(f"{ENS}/lookup/id/{tx[0]['transcript_id']}?expand=1", "ensembl/tmem174_canonical_transcript.json")
fetch(f"{ENS}/lookup/symbol/homo_sapiens/TMEM171", "ensembl/tmem171_gene.json")

for rs in ("rs199655211", "rs540236234", "rs662962"):
    fetch(f"{GWC}/associations?rs_id={rs}&size=100", f"gwas_catalog/{rs}.json")

Q = """query($id: String!) { variant(variantId: $id, dataset: gnomad_r4) { variant_id rsids
  exome { ac an populations { id ac an } } genome { ac an populations { id ac an } } } }"""
for name, (c, p, r, a) in VARIANTS.items():
    fetch(GNOMAD, f"gnomad/{name}.json", body={"query": Q, "variables": {"id": f"{c}-{p}-{r}-{a}"}})
print("00_fetch_api.py done")
