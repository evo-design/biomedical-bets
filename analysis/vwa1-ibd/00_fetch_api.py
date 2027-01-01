"""Cache the public web-API responses used by vwa1-ibd (called by fetch_data.sh).

Open Targets Platform GraphQL (release 26.09 when written): the UKB-PPP (European) credible sets for plasma VWA1 and
MXRA8, the variant-level rows (log Bayes factors, posterior effects) of every cis credible set on chromosome 1, and
the GWAS colocalisation rows of the two credible sets that colocalise with IBD.
Ensembl REST (GRCh38): pairwise LD in 1000 Genomes phase 3 Europeans for the variant pairs discussed, and Variant
Effect Predictor consequences of the VWA1 credible-set leads.
CrossRef: the record of Zhu et al. 2025, to check for a published correction or update.
GWAS Catalog REST API v2: study records (sample sizes) of the summary statistics used.

Each response is written once as JSON under DATA/vwa1-ibd/dl/api/ and never re-fetched while the file exists.
The Open Targets endpoint serves only its current release, so a fresh download may differ from release 26.09; the
release of the cached responses is stored in ot_meta.json and carried into numbers.json. Paged queries check that
every row was returned. Errors are raised, not swallowed.
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "vwa1-ibd" / "dl" / "api"
OUT.mkdir(parents=True, exist_ok=True)
OT = "https://api.platform.opentargets.org/api/v4/graphql"
STUDIES = {"VWA1": "UKB_PPP_EUR_VWA1_Q6PCB0_OID21421_v1", "MXRA8": "UKB_PPP_EUR_MXRA8_Q9BRK3_OID30583_v1"}

Q_STUDY = """query($sid: String!) { study(studyId: $sid) { id nSamples projectId target { id approvedSymbol }
 credibleSets(page: {index: 0, size: 200}) { count rows { studyLocusId variant { id rsIds } beta standardError
 pValueMantissa pValueExponent credibleSetIndex isTransQtl finemappingMethod } } } }"""
Q_LOCUS = """query($id: String!) { credibleSet(studyLocusId: $id) { studyLocusId
 locus(page: {index: 0, size: 3000}) { count rows { variant { id rsIds } beta standardError pValueMantissa
 pValueExponent logBF posteriorProbability is95CredibleSet is99CredibleSet } } } }"""
Q_COLOC = """query($id: String!) { credibleSet(studyLocusId: $id) { studyLocusId
 colocalisation(studyTypes: [gwas], page: {index: 0, size: 500}) { count rows { colocalisationMethod h3 h4 clpp
 betaRatioSignAverage numberColocalisingVariants otherStudyLocus { studyLocusId studyId variant { id }
 study { traitFromSource projectId } } } } } }"""
Q_META = "{ meta { apiVersion { x y z } dataVersion { year month iteration } } }"

# Variant pairs for 1000 Genomes European LD: the FinnGen IBD window lead (rs61766198) against the top shared variant
# of the MXRA8 credible set (rs9730511) and the VWA1 colocalising lead (rs112301494); and the two colocalising tops.
LD_PAIRS = [("rs61766198", "rs9730511"), ("rs61766198", "rs112301494"), ("rs112301494", "rs9730511")]
# VWA1 cis credible-set leads (epitope check: a missense lead could change antibody binding rather than abundance).
VEP_IDS = ["rs112301494", "rs3843248", "rs35564873", "rs115503338"]
ZHU_DOI = "10.1093/bib/bbaf633"
# GWAS Catalog study records (sample descriptions) for the summary statistics used.
GWASCAT = ["GCST90471061", "GCST90469968", "GCST90558090", "GCST90292538", "GCST90019464", "GCST90089386"]


def http(url, data=None, headers=None):
    last = None
    for attempt in range(6):
        try:
            req = urllib.request.Request(url, data=data, headers=headers or {})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception as e:  # retried, then raised
            last = e
            print(f"  retry {attempt + 1} for {url}: {e!r}", file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"request failed after retries: {url}: {last!r}")


def gql(query, variables):
    body = json.dumps({"query": query, "variables": variables}).encode()
    r = http(OT, data=body, headers={"Content-Type": "application/json"})
    if "errors" in r:
        raise RuntimeError(f"Open Targets error: {str(r['errors'])[:500]}")
    return r


def cache(name, fn):
    p = OUT / name
    if p.exists() and p.stat().st_size > 0:
        print(f"have {p}")
        return json.loads(p.read_text())
    print(f"get  {name}")
    obj = fn()
    p.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    time.sleep(0.5)
    return obj


cache("ot_meta.json", lambda: gql(Q_META, {}))
for gene, sid in STUDIES.items():
    st = cache(f"ot_study_{gene}.json", lambda sid=sid: gql(Q_STUDY, {"sid": sid}))["data"]["study"]
    if st is None or st["credibleSets"]["count"] == 0:
        raise RuntimeError(f"no credible sets returned for {sid}")
    if st["credibleSets"]["count"] != len(st["credibleSets"]["rows"]):
        raise RuntimeError(f"{sid}: {st['credibleSets']['count']} credible sets but {len(st['credibleSets']['rows'])} "
                           "rows returned (more than one page)")
    cis = [c for c in st["credibleSets"]["rows"] if not c["isTransQtl"] and c["variant"]["id"].startswith("1_")]
    if not cis:
        raise RuntimeError(f"no cis credible sets on chromosome 1 for {sid}")
    for c in cis:
        sl = c["studyLocusId"]
        loc = cache(f"ot_locus_{gene}_{sl}.json", lambda sl=sl: gql(Q_LOCUS, {"id": sl}))
        n = loc["data"]["credibleSet"]["locus"]["count"]
        if n > 3000 or n != len(loc["data"]["credibleSet"]["locus"]["rows"]):
            raise RuntimeError(f"locus {sl} has {n} rows, more than one page or not all returned")
        col = cache(f"ot_coloc_{gene}_{sl}.json", lambda sl=sl: gql(Q_COLOC, {"id": sl}))
        col = col["data"]["credibleSet"]["colocalisation"]
        if col["count"] != len(col["rows"]):
            raise RuntimeError(f"locus {sl}: {col['count']} colocalisation rows but {len(col['rows'])} returned")

for a, b in LD_PAIRS:
    url = (f"https://rest.ensembl.org/ld/human/pairwise/{a}/{b}?population_name=1000GENOMES:phase_3:EUR"
           ";content-type=application/json")
    r = cache(f"ensembl_ld_{a}_{b}.json", lambda url=url: http(url))
    if not r:
        raise RuntimeError(f"empty LD response for {a} {b}")
for rs in VEP_IDS:
    url = f"https://rest.ensembl.org/vep/human/id/{rs}?content-type=application/json"
    cache(f"ensembl_vep_{rs}.json", lambda url=url: http(url))

for g in GWASCAT:
    cache(f"gwascat_study_{g}.json", lambda g=g: http(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{g}"))

cache("crossref_zhu2025.json", lambda: http(f"https://api.crossref.org/works/{urllib.parse.quote(ZHU_DOI)}"))
print("00_fetch_api.py done")
