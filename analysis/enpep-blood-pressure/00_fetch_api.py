#!/usr/bin/env python3
"""Fetch and cache the public web-API responses used by this analysis (called by fetch_data.sh).

Writes raw JSON responses to DATA/enpep-blood-pressure/dl/api/. Existing non-empty files are kept, so the analysis
re-runs on the responses retrieved on 24 December 2026. Network errors propagate (no silent fallbacks).

  - GWAS Catalog REST API v2: every curated association for rs33966350 and rs6818198, and the study record of each
    accession that appears in them (sample sizes).
  - GTEx portal API v2, release v10: single-variant eQTL ("dyneqtl") of rs33966350 (chr4_110510288_G_A_b38) on
    ENPEP in 13 brain tissues, pituitary, kidney cortex and subcutaneous adipose. Each response carries per-donor
    normalised expression and genotypes.
  - Open Targets Platform GraphQL API: credible sets that contain rs33966350 (4_110510288_G_A), and the data release.
  - Ensembl REST: variant record and VEP consequences of rs33966350, ENPEP gene coordinates, the Ensembl release, and pairwise linkage
    disequilibrium (1000 Genomes phase 3, Europeans) for two variant pairs met in the CSF window.
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "enpep-blood-pressure" / "dl" / "api"
UA = {"User-Agent": "biomedical-bets-analysis/1.0"}


def fetch(url, dest, data=None, headers=None, tries=6):
    """Download url to dest unless dest exists; return the parsed JSON."""
    dest = OUT / dest
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = dict(UA, **(headers or {}))
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
            with urllib.request.urlopen(req, timeout=120) as r:
                body = r.read()
            break
        except Exception as e:  # retry transient errors, then re-raise the last one
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(5 * 2 ** k)
    parsed = json.loads(body)
    dest.write_bytes(body)
    print(f"got  {dest}", flush=True)
    time.sleep(0.5)
    return parsed


# ---------------------------------------------------------------- GWAS Catalog REST v2
accessions = set()
for rs in ("rs33966350", "rs6818198"):
    page = 0
    while True:
        d = fetch(f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id={rs}&size=200&page={page}",
                  f"gwascat/assoc_{rs}_p{page}.json")
        rows = d.get("_embedded", {}).get("associations", [])
        if not rows:
            raise RuntimeError(f"GWAS Catalog returned no associations for {rs}")
        accessions.update(a["accession_id"] for a in rows)
        pg = d["page"]
        if pg["number"] + 1 >= pg["totalPages"]:
            break
        page += 1
for acc in sorted(accessions):
    fetch(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}", f"gwascat/study_{acc}.json")

# ---------------------------------------------------------------- GTEx portal API v2, release v10
TISSUES = [
    "Brain_Nucleus_accumbens_basal_ganglia", "Brain_Putamen_basal_ganglia", "Brain_Caudate_basal_ganglia",
    "Brain_Hypothalamus", "Brain_Hippocampus", "Brain_Amygdala", "Brain_Substantia_nigra", "Brain_Cortex",
    "Brain_Frontal_Cortex_BA9", "Brain_Anterior_cingulate_cortex_BA24", "Brain_Cerebellum",
    "Brain_Cerebellar_Hemisphere", "Brain_Spinal_cord_cervical_c-1",
    "Pituitary", "Kidney_Cortex", "Adipose_Subcutaneous",
]
for t in TISSUES:
    q = urllib.parse.urlencode({"gencodeId": "ENSG00000138792.10", "variantId": "chr4_110510288_G_A_b38",
                                "tissueSiteDetailId": t, "datasetId": "gtex_v10"})
    d = fetch("https://gtexportal.org/api/v2/association/dyneqtl?" + q, f"gtex/dyneqtl_gtex_v10_{t}.json")
    if d.get("nes") is None:
        raise RuntimeError(f"GTEx returned no NES for {t}: {str(d)[:200]}")

# ---------------------------------------------------------------- Open Targets Platform GraphQL
OTQ = """query v($id:String!, $page:Pagination){ meta { dataVersion { year month iteration } }
  variant(variantId:$id){ id rsIds referenceAllele alternateAllele
  alleleFrequencies{ populationName alleleFrequency }
  credibleSets(page:$page){ count rows{ studyLocusId beta pValueMantissa pValueExponent finemappingMethod
     study{ id studyType traitFromSource projectId publicationFirstAuthor publicationDate nSamples nCases nControls
            biosample{biosampleName} target{approvedSymbol} }
     locus(variantIds:[$id]){ rows{ posteriorProbability beta standardError pValueMantissa pValueExponent variant{id} } } } } } }"""
page = 0
while True:
    body = json.dumps({"query": OTQ, "variables": {"id": "4_110510288_G_A", "page": {"index": page, "size": 100}}})
    d = fetch("https://api.platform.opentargets.org/api/v4/graphql", f"opentargets/variant_4_110510288_G_A_p{page}.json",
              data=body.encode(), headers={"Content-Type": "application/json"})
    if "errors" in d:
        raise RuntimeError(f"Open Targets error: {d['errors']}")
    cs = d["data"]["variant"]["credibleSets"]
    if (page + 1) * 100 >= cs["count"]:
        break
    page += 1

# ---------------------------------------------------------------- Ensembl REST
fetch("https://rest.ensembl.org/info/data?content-type=application/json", "ensembl/info_data.json")
fetch("https://rest.ensembl.org/variation/human/rs33966350?content-type=application/json", "ensembl/variation_rs33966350.json")
fetch("https://rest.ensembl.org/vep/human/id/rs33966350?content-type=application/json&canonical=1",
      "ensembl/vep_rs33966350.json")
fetch("https://rest.ensembl.org/lookup/id/ENSG00000138792?content-type=application/json", "ensembl/lookup_ENPEP.json")
for a, b in (("rs33966350", "rs139051778"), ("rs6818198", "rs2087160")):
    fetch(f"https://rest.ensembl.org/ld/human/pairwise/{a}/{b}?population_name=1000GENOMES:phase_3:EUR;content-type=application/json",
          f"ensembl/ld_{a}_{b}_EUR.json")
print("00_fetch_api.py: done")
