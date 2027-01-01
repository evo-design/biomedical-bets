#!/usr/bin/env python3
"""Fetch and cache the public web-API responses used by this analysis (called by fetch_data.sh).

Raw responses go to DATA/atp13a1-platelets/dl/<source>/. Existing non-empty files are kept, so re-runs use the
responses retrieved on 25-26 December 2026. Network errors propagate after retries (no silent fallbacks).

  Genebass (main.genebass.org; UK Biobank 394,841 exomes, SAIGE-GENE+ results):
    - ATP13A1 gene PheWAS for the pLoF, missense|LC and synonymous burden sets;
    - the pLoF gene PheWAS of two reference genes of inherited macrothrombocytopenia (TUBB1, GP1BA);
    - the gene QC table of the pLoF burden set (QC flags and genomic control lambda of every gene);
    - the phenotype list (sample size of each analysis);
    - per-variant QC and annotation (LOFTEE) records;
    - per-variant association results for platelet count, plateletcrit and mean platelet volume (UK Biobank fields
      30080, 30090, 30100; inverse-normal transformed). The platelet distribution width table (30110) returned HTTP
      500 on every attempt, so platelet distribution width is used at the gene level only.
  Ensembl REST (GRCh38, 1000 Genomes phase 3): pairwise linkage disequilibrium of rs45522544 and rs3841260 in
    Europeans (EUR) and British (GBR), and the population allele frequencies of both variants.
  GTEx portal API v2 (release v8): significant single-tissue eQTLs of rs3841260, and its whole-blood association with
    ATP13A1 (dynamic eQTL endpoint, which returns the test for one gene-variant-tissue triple).
  IMPC statistical results (www.ebi.ac.uk/mi/impc/solr): Atp13a1 heterozygous knockout mice, haematology platelet
    count.
"""
import gzip
import json
import sys
import time
import urllib.parse
import urllib.request

from common import DL, ENSG, VA_TRAITS, LEAD_SNV, DEL, DEL_GTEX, GTEX_GENCODE, REF_GENES, analysis_id

UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
GB = "https://main.genebass.org/api"
ENS = "https://rest.ensembl.org"
GTEX = "https://gtexportal.org/api/v2"
IMPC = "https://www.ebi.ac.uk/mi/impc/solr/statistical-result/select"


def fetch(url, dest, headers=None, tries=6):
    """Download url to DL/dest unless it exists; return the parsed JSON."""
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = dict(UA, **(headers or {}))
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=h)
            with urllib.request.urlopen(req, timeout=600) as r:
                body = r.read()
            if body[:2] == b"\x1f\x8b":
                body = gzip.decompress(body)
            parsed = json.loads(body)
            break
        except Exception as e:  # retry transient errors (Genebass returns occasional HTTP 500s), then re-raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(10 * 2 ** k)
    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.write_bytes(body)
    tmp.replace(dest)
    print(f"got  {dest}", flush=True)
    time.sleep(1)
    return parsed


# ------------------------------------------------------------------ Genebass
for s, q in [("pLoF", "pLoF"), ("missenseLC", "missense%7CLC"), ("synonymous", "synonymous")]:
    j = fetch(f"{GB}/phewas/{ENSG}?burdenSet={q}", f"genebass/phewas_{ENSG}_{s}.json")
    if not j.get("phewas"):
        raise RuntimeError(f"Genebass PheWAS {s} is empty")
for sym, ens in REF_GENES.items():    # reference genes of inherited thrombocytopenias (positive controls)
    j = fetch(f"{GB}/phewas/{ens}?burdenSet=pLoF", f"genebass/phewas_{ens}_pLoF.json")
    if not j.get("phewas"):
        raise RuntimeError(f"Genebass PheWAS pLoF is empty for {sym}")
gqc = fetch(f"{GB}/gene-qc/burden-set/pLoF", "genebass/geneqc_pLoF.json")    # per-gene QC flags and lambda (all genes)
if not gqc:
    raise RuntimeError("Genebass gene QC table is empty")
ph = fetch(f"{GB}/phenotypes", "genebass/phenotypes.json")    # sample sizes and trait descriptions
if not ph:
    raise RuntimeError("Genebass phenotype list is empty")
vq = fetch(f"{GB}/gene/{ENSG}/variant-qc", f"genebass/variantqc_{ENSG}.json")
if not vq:
    raise RuntimeError("Genebass variant QC is empty")
for code in VA_TRAITS:
    va = fetch(f"{GB}/gene/{ENSG}/variant-associations/{analysis_id(code)}", f"genebass/va_{ENSG}_{code}.json")
    if not va:
        raise RuntimeError(f"Genebass variant associations empty for {code}")

# ------------------------------------------------------------------ Ensembl REST (GRCh38)
J = {"Content-Type": "application/json"}
for pop in ["EUR", "GBR"]:
    fetch(f"{ENS}/ld/human/pairwise/{LEAD_SNV}/{DEL}?population_name=1000GENOMES:phase_3:{pop}",
          f"ensembl/ld_{LEAD_SNV}_{DEL}_{pop}.json", J)
for rs in [LEAD_SNV, DEL]:
    fetch(f"{ENS}/variation/human/{rs}?pops=1", f"ensembl/variation_{rs}.json", J)

# ------------------------------------------------------------------ GTEx v8
fetch(f"{GTEX}/association/singleTissueEqtl?variantId={DEL_GTEX}&datasetId=gtex_v8", f"gtex/steqtl_{DEL}.json")
fetch(f"{GTEX}/association/dyneqtl?gencodeId={GTEX_GENCODE}&variantId={DEL_GTEX}&tissueSiteDetailId=Whole_Blood"
      f"&datasetId=gtex_v8", f"gtex/dyneqtl_{DEL}_ATP13A1_Whole_Blood.json")

# ------------------------------------------------------------------ IMPC
q = 'marker_symbol:Atp13a1 AND parameter_name:"Platelet count"'
fetch(f"{IMPC}?q={urllib.parse.quote(q)}&wt=json&rows=100", "impc/atp13a1_platelet_count.json")
print("00_fetch_api.py: done", flush=True)
