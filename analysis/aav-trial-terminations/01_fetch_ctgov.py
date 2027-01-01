#!/usr/bin/env python3
"""Download full ClinicalTrials.gov study records (API v2) for the AAV search net.

    python3 -I analysis/aav-trial-terminations/01_fetch_ctgov.py

Four queries, each limited to interventional studies:
  q1_adeno_associated  query.term adeno-associated
  q2_aav_tokens        query.term AAV, rAAV, scAAV and serotype tokens (the registry search matches whole tokens, so
                       "AAV2" is not found by "AAV")
  q3_gene_therapy      query.term "gene therapy" OR "gene transfer"
  q4_genetic           intervention type GENETIC
Pages are written as gzipped JSON to $BB_DATA/aav-trial-terminations/ctgov/<query>/page_NNNN.json.gz with
manifest.json (API version, dataTimestamp, query, record count). A query whose manifest exists is skipped, so a second
run does not contact the API. Failures raise; nothing is skipped silently.
"""
import gzip
import json
import shutil
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CTGOV  # noqa: E402

API = "https://clinicaltrials.gov/api/v2"
FILTER = "AREA[StudyType]INTERVENTIONAL"
TOKENS = ["AAV", "rAAV", "scAAV", "AAV1", "AAV2", "AAV3", "AAV3B", "AAV4", "AAV5", "AAV6", "AAV7", "AAV8", "AAV9",
          "AAV10", "AAVrh8", "AAVrh10", "AAVrh.10", "AAVrh74", "AAVrh.74", "AAVhu68", "AAV.hu68", "AAV2/2", "AAV2/5",
          "AAV2/6", "AAV2/8", "AAV2.7m8", "AAV-Spark100", "AAVAnc80", "Anc80"]
QUERIES = {
    "q1_adeno_associated": {"query.term": "adeno-associated"},
    "q2_aav_tokens": {"query.term": " OR ".join(TOKENS)},
    "q3_gene_therapy": {"query.term": '"gene therapy" OR "gene transfer"'},
    "q4_genetic": {"query.term": "AREA[InterventionType]GENETIC"},
}
PAGE_SIZE = 200
HEADERS = {"User-Agent": "research-script (python urllib)", "Accept": "application/json"}


def get(url, tries=6):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read()
        except Exception as e:  # retry transient network errors, then fail loudly
            print(f"warning: attempt {i + 1} failed for {url[:120]}: {e}", flush=True)
            if i == tries - 1:
                raise
            time.sleep(10 * (i + 1))


def fetch(name, params):
    dest = CTGOV / name
    if (dest / "manifest.json").exists():
        print(f"{name}: cached ({dest})")
        return
    tmp = CTGOV / f".{name}.partial"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    version = json.loads(get(f"{API}/version"))
    token, page, n, total = None, 0, 0, None
    while True:
        p = dict(params, **{"filter.advanced": FILTER, "pageSize": str(PAGE_SIZE), "format": "json",
                            "countTotal": "true"})
        if token:
            p["pageToken"] = token
        d = json.loads(get(f"{API}/studies?" + urllib.parse.urlencode(p)))
        if total is None:
            total = d.get("totalCount")
        studies = d.get("studies", [])
        with gzip.open(tmp / f"page_{page:04d}.json.gz", "wt", encoding="utf-8") as fh:
            json.dump(studies, fh)
        n += len(studies)
        page += 1
        print(f"{name}: page {page}, {n}/{total}", flush=True)
        token = d.get("nextPageToken")
        if not token:
            break
        time.sleep(1)
    if total is not None and n != total:
        raise RuntimeError(f"{name}: fetched {n} records but totalCount was {total}")
    if n == 0:
        raise RuntimeError(f"{name}: query returned no records")
    manifest = {"query_name": name, "params": params, "filter.advanced": FILTER, "records": n, "pages": page,
                "apiVersion": version.get("apiVersion"), "dataTimestamp": version.get("dataTimestamp"),
                "accessed": time.strftime("%Y-%m-%d")}
    (tmp / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    if dest.exists():
        shutil.rmtree(dest)
    tmp.rename(dest)
    print(f"{name}: done, {n} records, dataTimestamp {manifest['dataTimestamp']}")


def main():
    CTGOV.mkdir(parents=True, exist_ok=True)
    for name, params in QUERIES.items():
        fetch(name, params)


if __name__ == "__main__":
    main()
