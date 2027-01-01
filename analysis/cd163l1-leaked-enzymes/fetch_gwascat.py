"""Small public-API clients used by fetch_data.sh (run with python -I).

    python -I fetch_gwascat.py studies PUBMED_ID OUT.tsv        # every GWAS Catalog study of a publication
    python -I fetch_gwascat.py assoc LD.json LEAD_RSID OUT.tsv   # every catalogued association of the lead and its proxies
    python -I fetch_gwascat.py alleles LD.json LEAD_RSID OUT.tsv # Ensembl alleles and minor allele of the same variants
    python -I fetch_gwascat.py header URL                        # first line of a remote bgzip file, to stdout

All write to OUT.part and rename on success, and fail loudly on any HTTP error other than 404 (no associations)."""
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from pathlib import Path

API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
ENSEMBL = "https://rest.ensembl.org/variation/homo_sapiens"
UA = "biomedical-bets-analysis/1.0 (python urllib)"


def get(url, tries=6, data=None):
    last = None
    for i in range(tries):
        try:
            headers = {"User-Agent": UA, "Accept": "application/json"}
            if data is not None:
                headers["Content-Type"] = "application/json"
            req = urllib.request.Request(url, headers=headers, data=data)
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            last = e
        except Exception as e:  # network errors: retry, then fail
            last = e
        print(f"WARN {url}: {last}; retry {i + 1}", file=sys.stderr)
        time.sleep(10 * (i + 1))
    raise RuntimeError(f"request failed: {url}: {last}")


def pages(path, params):
    page = 0
    while True:
        q = dict(params, size=100, page=page)
        d = get(f"{API}/{path}?{urllib.parse.urlencode(q)}")
        if d is None:
            return
        yield d
        pg = d.get("page", {})
        page += 1
        if page >= pg.get("totalPages", 0):
            return
        time.sleep(0.5)


def write(out, header, rows):
    with open(out + ".part", "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    Path(out + ".part").rename(out)


def studies(pmid, out):
    rows = []
    for d in pages("studies", {"pubmed_id": pmid}):
        for s in d.get("_embedded", {}).get("studies", []):
            rows.append((s["accession_id"], s["disease_trait"], str(s.get("full_summary_stats_available")),
                         s.get("full_summary_stats") or ""))
    if not rows:
        raise SystemExit(f"no studies returned for PubMed {pmid}")
    rows.sort()
    write(out, ["accession", "trait", "full_ss", "url"], rows)
    print(f"PubMed {pmid}: {len(rows)} studies")


def variants(ld_json, lead):
    ld = json.load(open(ld_json))
    if not ld:
        raise SystemExit(f"empty LD list in {ld_json}")
    return [lead] + sorted({x["variation2"] for x in ld})


def assoc(ld_json, lead, out):
    rows = []
    for rs in variants(ld_json, lead):
        for d in pages("associations", {"rs_id": rs}):
            for a in d.get("_embedded", {}).get("associations", []):
                ea = ";".join(f"{s['rs_id']}-{s['effect_allele']}" for s in a.get("snp_allele", []))
                rows.append([rs, ea, ";".join(a.get("reported_trait") or []), str(a.get("beta")),
                             str(a.get("p_value")), str(a.get("risk_frequency")), str(a.get("accession_id")),
                             str(a.get("pubmed_id")), str(a.get("first_author"))])
        time.sleep(0.3)
    rows.sort()
    if not rows:
        raise SystemExit(f"no associations returned for {lead} or any proxy")
    write(out, ["query_rsid", "snp_allele", "reported_trait", "beta", "p_value", "risk_frequency", "study_accession",
                "pubmed_id", "first_author"], rows)
    print(f"{len(rows)} associations")


def alleles(ld_json, lead, out):
    ids = variants(ld_json, lead)
    d = get(ENSEMBL, data=json.dumps({"ids": ids}).encode())
    rows = []
    for rs in ids:
        v = d.get(rs) or next((x for x in d.values() if rs in (x.get("synonyms") or [])), None)
        if v is None:
            if rs == lead:
                raise SystemExit(f"Ensembl returned no record for the lead {rs}")
            print(f"WARN Ensembl returned no record for proxy {rs}; it is left out of the allele table",
                  file=sys.stderr)
            continue
        m = [x for x in v.get("mappings", []) if x.get("assembly_name") == "GRCh38" and x.get("seq_region_name") == "12"]
        if len(m) != 1:
            raise SystemExit(f"{rs}: {len(m)} GRCh38 chr12 mappings")
        rows.append([rs, str(m[0]["start"]), m[0]["allele_string"], str(v.get("minor_allele")), str(v.get("MAF"))])
    write(out, ["rsid", "pos38", "allele_string", "minor_allele", "maf_1000g"], rows)
    print(f"{len(rows)} variants")


def header(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Range": "bytes=0-65535"})
    with urllib.request.urlopen(req, timeout=120) as r:
        data = r.read()
    line = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(data).split(b"\n", 1)[0].decode()
    if not line.startswith("chr\tpos"):
        raise SystemExit(f"unexpected first line in {url}: {line[:80]}")
    print(line)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "studies":
        studies(sys.argv[2], sys.argv[3])
    elif mode == "assoc":
        assoc(sys.argv[2], sys.argv[3], sys.argv[4])
    elif mode == "alleles":
        alleles(sys.argv[2], sys.argv[3], sys.argv[4])
    elif mode == "header":
        header(sys.argv[2])
    else:
        sys.exit(__doc__)
