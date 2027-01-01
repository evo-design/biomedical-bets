"""A small GWAS Catalog REST v2 client used by fetch_data.sh (run with python -I).

    python -I fetch_gwascat.py studies PUBMED_ID OUT.tsv     # every study of a publication: accession, trait, sumstats URL

It writes to OUT.tsv.part and renames it on success, and fails loudly on any HTTP error other than 404."""
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
UA = "biomedical-bets-analysis/1.0 (python urllib)"


def get(url, tries=6):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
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
        q = dict(params, size=500 if path == "studies" else 200, page=page)
        d = get(f"{API}/{path}?{urllib.parse.urlencode(q)}")
        if d is None:
            return
        yield d
        pg = d.get("page", {})
        page += 1
        if page >= pg.get("totalPages", 0):
            return
        time.sleep(0.5)


def studies(pmid, out):
    rows = []
    for d in pages("studies", {"pubmed_id": pmid}):
        for s in d.get("_embedded", {}).get("studies", []):
            rows.append((s["accession_id"], s["disease_trait"], str(s.get("full_summary_stats_available")),
                         s.get("full_summary_stats") or ""))
    if not rows:
        raise SystemExit(f"no studies returned for PubMed {pmid}")
    rows.sort()
    with open(out + ".part", "w") as f:
        f.write("accession\ttrait\tfull_ss\turl\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    Path(out + ".part").rename(out)
    print(f"PubMed {pmid}: {len(rows)} studies")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "studies":
        studies(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
