"""Fetch the public summary statistics and web-API records used by gallstone-gut-proteins (called by fetch_data.sh).

1. Loya et al. 2025 UKB-PPP plasma protein GWAS (GWAS Catalog harmonised files): remote tabix at the three sites.
2. Gallstone disease: UK Biobank whole-genome sequencing (GWAS Catalog GCST90473879) and FinnGen R12 K11_CHOLELITH,
   remote tabix at the three sites.
3. GWAS Catalog REST API v2 study records of every summary-statistics file used (trait, sample size).
4. Open Targets Platform GraphQL API (release 26.09 when fetched): every credible set that contains rs11239528, and
   the colocalisation rows of the UKB-PPP protein credible sets among them.
5. GTEx Portal API v2 (GTEx v10): eQTL effect of rs11239528 on WASHC2C and MARCHF8 in five tissues (normalised effect
   size and P value only; per-sample values are not kept).
6. Ensembl REST (release recorded in ensembl_info_data.json): the predicted consequence of rs2291428 on the canonical
   MARCHF8 transcript (VEP) and its pairwise linkage disequilibrium with rs11239528 in 1000 Genomes phase 3 Europeans.

Every response is written once under DATA/gallstone-gut-proteins/dl/ and never re-fetched while the file exists.
Network errors are retried and then raised.
"""
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import API, DL, GALL, GTEX_GENES, GTEX_TISSUES, LOYA, OT_VARIANT, SITES, loya_url  # noqa: E402

PY_BIN = Path(sys.executable).parent
TABIX = os.environ.get("BB_TABIX") or (str(PY_BIN / "tabix") if (PY_BIN / "tabix").exists() else "tabix")
REGIONS = [f"{c}:{p}-{p}" for c, p, *_ in SITES.values()]
OT = "https://api.platform.opentargets.org/api/v4/graphql"
FINNGEN = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{}.gz"


def retry(fn, what, tries=6):
    last = None
    for k in range(tries):
        try:
            return fn()
        except Exception as e:  # retried, then raised
            last = e
            print(f"  retry {k + 1} for {what}: {e!r}", file=sys.stderr)
            time.sleep(10 * (k + 1))
    raise RuntimeError(f"failed after {tries} tries: {what}: {last!r}")


def http_json(url, data=None, headers=None):
    def go():
        req = urllib.request.Request(url, data=data, headers=headers or {"Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=180) as r:
            return json.load(r)
    return retry(go, url)


def first_line(url):
    """Header line of a bgzipped summary-statistics file (GWAS-SSF keeps it unprefixed, so tabix omits it)."""
    def go():
        req = urllib.request.Request(url, headers={"Range": "bytes=0-65535"})
        with urllib.request.urlopen(req, timeout=180) as r:
            raw = r.read()
        return zlib.decompressobj(31).decompress(raw).split(b"\n")[0].decode()
    return retry(go, url)


def tabix_sites(url, dest, header=None):
    """Rows at the three sites, with the column header on top. header=None reads the unprefixed first line."""
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    hdr = first_line(url) if header is None else None

    def go():
        with tempfile.TemporaryDirectory() as tmp:  # tabix saves the remote index in the working directory
            args = [TABIX] + (["-h"] if header == "hash" else []) + [url] + REGIONS
            r = subprocess.run(args, cwd=tmp, capture_output=True, text=True, timeout=600)
            if r.returncode != 0:
                raise RuntimeError(r.stderr.strip()[:300])
            return r.stdout
    out = retry(go, url)
    lines = [ln for ln in out.split("\n") if ln]
    if header == "hash":
        if not lines or not lines[0].startswith("#"):
            raise RuntimeError(f"no header returned for {url}")
        lines[0] = lines[0].lstrip("#")
        body = lines[1:]
    else:
        lines = [hdr] + lines
        body = lines[1:]
    if not body:
        raise RuntimeError(f"remote tabix returned no rows for {url}")
    dest.write_text("\n".join(lines) + "\n")
    print(f"got  {dest} ({len(body)} rows)")


def cache(name, fn):
    p = API / name
    if p.exists() and p.stat().st_size > 0:
        print(f"have {p}")
        return json.loads(p.read_text())
    API.mkdir(parents=True, exist_ok=True)
    print(f"get  {name}")
    obj = fn()
    p.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    time.sleep(0.3)
    return obj


def gql(query, variables):
    body = json.dumps({"query": query, "variables": variables}).encode()
    r = http_json(OT, data=body, headers={"Content-Type": "application/json"})
    if "errors" in r:
        raise RuntimeError(f"Open Targets error: {str(r['errors'])[:500]}")
    return r["data"]


Q_META = "{ meta { apiVersion { x y z } dataVersion { year month iteration } } }"
Q_VARIANT = """query($v:String!,$i:Int!){ variant(variantId:$v){ id rsIds
 credibleSets(page:{index:$i,size:50}){ count rows{
  studyLocusId pValueMantissa pValueExponent beta standardError finemappingMethod
  variant{ id rsIds }
  study{ id studyType traitFromSource projectId publicationFirstAuthor publicationDate nSamples nCases
         target{ approvedSymbol id } biosample{ biosampleName } }
  locus(variantIds:[$v]){ rows{ posteriorProbability beta standardError pValueMantissa pValueExponent } }
 } } } }"""
Q_COLOC = """query($s:String!,$i:Int!){ credibleSet(studyLocusId:$s){ studyLocusId
 study{ id traitFromSource target{ approvedSymbol } }
 colocalisation(studyTypes:[gwas,eqtl,pqtl,sqtl,tuqtl,sceqtl,scpqtl,scsqtl,sctuqtl],page:{index:$i,size:100}){
  count rows{ colocalisationMethod h3 h4 clpp betaRatioSignAverage numberColocalisingVariants rightStudyType
   otherStudyLocus{ studyLocusId variant{ id rsIds } beta pValueMantissa pValueExponent
    study{ id studyType traitFromSource projectId publicationFirstAuthor target{ approvedSymbol }
           biosample{ biosampleName } } } } } } }"""


def ot_variant(vid):
    rows, i = [], 0
    while True:
        d = gql(Q_VARIANT, {"v": vid, "i": i})["variant"]
        cs = d["credibleSets"]
        rows += cs["rows"]
        if len(rows) >= cs["count"] or not cs["rows"]:
            break
        i += 1
    if len(rows) != cs["count"]:
        raise RuntimeError(f"{vid}: got {len(rows)} of {cs['count']} credible sets")
    return {"variant": d["id"], "rsIds": d["rsIds"], "count": cs["count"], "rows": rows}


def ot_coloc(sl):
    rows, i = [], 0
    while True:
        d = gql(Q_COLOC, {"s": sl, "i": i})["credibleSet"]
        c = d["colocalisation"]
        rows += c["rows"]
        if len(rows) >= c["count"] or not c["rows"]:
            break
        i += 1
    if len(rows) != c["count"]:
        raise RuntimeError(f"{sl}: got {len(rows)} of {c['count']} colocalisation rows")
    return {"studyLocusId": d["studyLocusId"], "study": d["study"], "count": c["count"], "rows": rows}


def main():
    # 1. Loya et al. 2025 plasma proteins
    for prot, acc in sorted(LOYA.items()):
        tabix_sites(loya_url(acc), DL / "loya" / f"{prot}_{acc}.tsv")
    # 2. gallstone disease
    acc = GALL["UKB"][0]
    tabix_sites(loya_url(acc), DL / "gallstones" / f"UKB_{acc}.tsv")
    tabix_sites(FINNGEN.format(GALL["FinnGen"][0]), DL / "gallstones" / "FinnGen_R12_K11_CHOLELITH.tsv",
                header="hash")
    # 3. GWAS Catalog study records
    for acc in sorted(list(LOYA.values()) + [GALL["UKB"][0]]):
        cache(f"gwascat_study_{acc}.json", lambda acc=acc: http_json(f"https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}"))
    # 4. Open Targets
    cache("ot_meta.json", lambda: gql(Q_META, {}))
    v = cache(f"ot_variant_{OT_VARIANT}.json", lambda: ot_variant(OT_VARIANT))
    pq = sorted({r["studyLocusId"] for r in v["rows"] if r["study"]["studyType"] == "pqtl"
                 and r["study"]["projectId"] == "UKB_PPP_EUR"})
    if not pq:
        raise RuntimeError("no UKB-PPP protein credible set contains the variant")
    for sl in pq:
        cache(f"ot_coloc_{sl}.json", lambda sl=sl: ot_coloc(sl))
    # 5. GTEx v10
    for g in GTEX_GENES:
        ref = cache(f"gtex_gene_{g}.json", lambda g=g: http_json(
            "https://gtexportal.org/api/v2/reference/gene?" + urllib.parse.urlencode(
                {"geneId": g, "gencodeVersion": "v39", "genomeBuild": "GRCh38/hg38"})))
        gid = [r for r in ref["data"] if r["geneSymbol"] == g][0]["gencodeId"]
        for t in GTEX_TISSUES:
            def dyn(gid=gid, t=t):
                r = http_json("https://gtexportal.org/api/v2/association/dyneqtl?" + urllib.parse.urlencode(
                    {"gencodeId": gid, "variantId": "chr10_45459588_A_G_b38", "tissueSiteDetailId": t,
                     "datasetId": "gtex_v10"}))
                keep = ["gencodeId", "geneSymbol", "tissueSiteDetailId", "variantId", "nes", "error", "pValue",
                        "pValueThreshold", "tStatistic", "maf", "homoRefCount", "hetCount", "homoAltCount"]
                return {k: r.get(k) for k in keep}
            cache(f"gtex_v10_{g}_{t}.json", dyn)
    # 6. Ensembl REST: rs2291428 (the MARCHF8 missense variant that leads two protein credible sets)
    E = "https://rest.ensembl.org"
    cache("ensembl_info_data.json", lambda: http_json(f"{E}/info/data?content-type=application/json"))

    def vep():
        d = http_json(f"{E}/vep/human/id/rs2291428?content-type=application/json;canonical=1")[0]
        keep = ["transcript_id", "gene_symbol", "canonical", "consequence_terms", "amino_acids", "protein_start",
                "variant_allele"]
        tc = [{k: t.get(k) for k in keep} for t in d["transcript_consequences"]
              if t.get("gene_symbol") == "MARCHF8" and t.get("canonical") == 1]
        return {"id": d["id"], "allele_string": d["allele_string"],
                "most_severe_consequence": d["most_severe_consequence"], "canonical_marchf8": tc}
    cache("ensembl_vep_rs2291428.json", vep)
    cache("ensembl_ld_rs11239528_rs2291428_EUR.json", lambda: http_json(
        f"{E}/ld/human/pairwise/rs11239528/rs2291428?population_name=1000GENOMES:phase_3:EUR;"
        "content-type=application/json"))
    print("00_fetch.py done")


if __name__ == "__main__":
    main()
