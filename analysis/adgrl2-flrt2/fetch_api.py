"""Small clients for public REST and GraphQL APIs used by fetch_data.sh (run with python -I).

    python -I fetch_api.py studies PUBMED_ID OUT.tsv      GWAS Catalog: every study of a publication (accession, trait)
    python -I fetch_api.py study ACC[,ACC...] OUT.json    GWAS Catalog: study records (sample size, PubMed ID)
    python -I fetch_api.py assoc RSID OUT.json            GWAS Catalog: every cataloged association of a variant
    python -I fetch_api.py credsets STUDY_ID OUT.json     Open Targets Platform: every credible set of a study, all variants
    python -I fetch_api.py gtex VARIANT_ID DATASET OUT.json   GTEx Portal v2: single-tissue eQTLs (gtex_v8, gtex_v10)
    python -I fetch_api.py gtexvar RSID DATASET OUT.json      GTEx Portal v2: the variant record (is it genotyped?)
    python -I fetch_api.py gtexindep GENCODE_ID TISSUE DATASET OUT.json   GTEx Portal v2: independent eQTLs of a gene
    python -I fetch_api.py ld RSID1 RSID2 OUT.json        Ensembl REST: pairwise LD in 1000 Genomes phase 3 Europeans
    python -I fetch_api.py vep RSID OUT.json              Ensembl REST: VEP consequences (SIFT, PolyPhen) of a variant
    python -I fetch_api.py genes REGION OUT.json          Ensembl REST: protein-coding genes overlapping chr:start-end
    python -I fetch_api.py canonical GENE_ID OUT.json     Ensembl REST: coordinates of a gene's canonical transcript

Each writes OUT.part and renames it on success. HTTP and API errors are retried a few times and then raised.
"""
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

UA = "biomedical-bets-analysis/1.0 (python urllib)"
GWAS = "https://www.ebi.ac.uk/gwas/rest/api/v2"
OT = "https://api.platform.opentargets.org/api/v4/graphql"
ENS = "https://rest.ensembl.org"


def request(url, data=None, headers=None, tries=6, allow_404=False):
    last = None
    for i in range(tries):
        try:
            h = {"User-Agent": UA, "Accept": "application/json"}
            h.update(headers or {})
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=h), timeout=180) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404 and allow_404:
                return None
            last = e
        except Exception as e:  # network errors: retried, then raised below
            last = e
        print(f"WARN {url}: {last!r}; retry {i + 1}", file=sys.stderr, flush=True)
        time.sleep(10 * (i + 1))
    raise RuntimeError(f"request failed: {url}: {last!r}")


def write(out, obj):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    part = out.with_name(out.name + ".part")
    if isinstance(obj, str):
        part.write_text(obj)
    else:
        part.write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    part.rename(out)


def studies(pmid, out):
    rows, page = [], 0
    while True:
        q = urllib.parse.urlencode({"pubmed_id": pmid, "size": 500, "page": page})
        d = request(f"{GWAS}/studies?{q}")
        for s in d.get("_embedded", {}).get("studies", []):
            rows.append((s["accession_id"], s["disease_trait"], str(s.get("full_summary_stats_available")),
                         s.get("full_summary_stats") or ""))
        page += 1
        if page >= d.get("page", {}).get("totalPages", 0):
            break
        time.sleep(0.5)
    if not rows:
        raise SystemExit(f"no studies returned for PubMed {pmid}")
    rows.sort()
    write(out, "accession\ttrait\tfull_ss\turl\n" + "".join("\t".join(r) + "\n" for r in rows))
    print(f"PubMed {pmid}: {len(rows)} studies")


def study(accs, out):
    res = {}
    for a in accs.split(","):
        d = request(f"{GWAS}/studies/{a}")
        res[a] = {k: d.get(k) for k in ("accession_id", "disease_trait", "initial_sample_size", "pubmed_id",
                                         "discovery_ancestry", "cohort")}
        time.sleep(0.3)
    write(out, res)
    print(f"{len(res)} study records")


def assoc(rsid, out):
    d = request(f"{GWAS}/associations?{urllib.parse.urlencode({'rs_id': rsid, 'size': 200})}", allow_404=True)
    rows = []
    for a in (d or {}).get("_embedded", {}).get("associations", []):
        rows.append({"accession_id": a.get("accession_id"), "reported_trait": a.get("reported_trait"),
                     "snp_allele": a.get("snp_allele"), "beta": a.get("beta"), "p_value": a.get("p_value"),
                     "pubmed_id": a.get("pubmed_id"), "first_author": a.get("first_author")})
    if not rows:
        raise SystemExit(f"no cataloged associations for {rsid}")
    rows.sort(key=lambda r: (str(r["accession_id"]), str(r["reported_trait"])))
    write(out, rows)
    print(f"{rsid}: {len(rows)} associations")


CS_QUERY = """query($id: String!, $index: Int!) {
  meta { dataVersion { year month } }
  study(studyId: $id) { id traitFromSource
    credibleSets(page: {index: $index, size: 5}) { count rows {
      studyLocusId finemappingMethod confidence beta pValueMantissa pValueExponent
      variant { id rsIds }
      locus(page: {index: 0, size: 200}) { count rows {
        variant { id rsIds } posteriorProbability beta pValueMantissa pValueExponent } } } } } }"""


def gql(variables):
    body = json.dumps({"query": CS_QUERY, "variables": variables}).encode()
    d = request(OT, data=body, headers={"Content-Type": "application/json"})
    if d.get("errors"):
        raise RuntimeError(f"GraphQL errors: {d['errors']}")
    return d["data"]


def credsets(study_id, out):
    first = gql({"id": study_id, "index": 0})
    cs = first["study"]["credibleSets"]
    rows, index = list(cs["rows"]), 1
    while len(rows) < cs["count"]:
        more = gql({"id": study_id, "index": index})["study"]["credibleSets"]["rows"]
        if not more:
            raise RuntimeError(f"Open Targets returned {len(rows)} of {cs['count']} credible sets")
        rows += more
        index += 1
    for r in rows:
        if r["locus"]["count"] > len(r["locus"]["rows"]):
            raise RuntimeError(f"credible set {r['studyLocusId']} truncated")
    rows.sort(key=lambda r: r["studyLocusId"])
    first["study"]["credibleSets"]["rows"] = rows
    write(out, first)
    print(f"{study_id}: {len(rows)} credible sets (Open Targets {first['meta']['dataVersion']})")


def gtex(variant, dataset, out):
    q = urllib.parse.urlencode({"variantId": variant, "datasetId": dataset, "itemsPerPage": 1000})
    d = request(f"https://gtexportal.org/api/v2/association/singleTissueEqtl?{q}")
    if d.get("paging_info", {}).get("numberOfPages", 1) > 1:
        raise RuntimeError("GTEx answer has more than one page")
    d["data"] = sorted(d.get("data", []), key=lambda r: (r["geneSymbol"], r["tissueSiteDetailId"]))
    write(out, d)
    print(f"{variant}: {len(d['data'])} eQTLs")


def gtexvar(rsid, dataset, out):
    q = urllib.parse.urlencode({"snpId": rsid, "datasetId": dataset})
    d = request(f"https://gtexportal.org/api/v2/dataset/variant?{q}")
    if not d.get("data"):
        raise SystemExit(f"{rsid} is not in GTEx {dataset}")
    write(out, d)
    print(f"{rsid}: GTEx {dataset} variant {d['data'][0]['variantId']}")


def gtexindep(gencode_id, tissue, dataset, out):
    q = urllib.parse.urlencode({"gencodeId": gencode_id, "tissueSiteDetailId": tissue, "datasetId": dataset})
    d = request(f"https://gtexportal.org/api/v2/association/independentEqtl?{q}")
    if d.get("paging_info", {}).get("numberOfPages", 1) > 1:
        raise RuntimeError("GTEx answer has more than one page")
    if not d.get("data"):
        raise SystemExit(f"no independent eQTLs for {gencode_id} in {tissue} ({dataset})")
    d["data"] = sorted(d["data"], key=lambda r: (r["rank"], r["variantId"]))
    write(out, d)
    print(f"{gencode_id} {tissue} {dataset}: {len(d['data'])} independent eQTLs")


def ld(r1, r2, out):
    q = urllib.parse.urlencode({"population_name": "1000GENOMES:phase_3:EUR"})
    d = request(f"{ENS}/ld/human/pairwise/{r1}/{r2}?{q}", headers={"Content-Type": "application/json"})
    if not d:
        raise SystemExit(f"Ensembl returned no LD value for {r1} and {r2}")
    write(out, d)
    print(f"LD {r1} {r2}: r2 {d[0]['r2']}")


def vep(rsid, out):
    d = request(f"{ENS}/vep/human/id/{rsid}?canonical=1", headers={"Content-Type": "application/json"})
    write(out, d)
    print(f"VEP {rsid}: {len(d)} records")


def canonical(gene_id, out):
    d = request(f"{ENS}/lookup/id/{gene_id}?expand=1", headers={"Content-Type": "application/json"})
    tx = [t for t in d.get("Transcript", []) if t.get("is_canonical")]
    if len(tx) != 1:
        raise SystemExit(f"expected one canonical transcript for {gene_id}, got {len(tx)}")
    t = tx[0]
    write(out, {"gene": d["display_name"], "gene_id": gene_id, "transcript": t["id"], "start": t["start"],
                "end": t["end"], "strand": t["strand"], "assembly": d.get("assembly_name")})
    print(f"{gene_id}: canonical {t['id']} {t['start']}-{t['end']} strand {t['strand']}")


def genes(region, out):
    q = "feature=gene;biotype=protein_coding"
    d = request(f"{ENS}/overlap/region/human/{region}?{q}", headers={"Content-Type": "application/json"})
    d = sorted([{k: g.get(k) for k in ("external_name", "id", "start", "end", "strand", "biotype")} for g in d],
               key=lambda g: (g["start"], g["id"]))
    write(out, d)
    print(f"{region}: {len(d)} protein-coding genes")


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    {"studies": studies, "study": study, "assoc": assoc, "credsets": credsets, "gtex": gtex, "gtexvar": gtexvar,
     "gtexindep": gtexindep, "ld": ld, "vep": vep, "genes": genes, "canonical": canonical}[cmd](*args)
