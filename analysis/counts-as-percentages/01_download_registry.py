"""Download every ClinicalTrials.gov study with posted results through the public API v2, 1,000 studies per page,
and cache each page as gzipped JSON; or, with --verify, check cached pages against their manifest.

  python3 01_download_registry.py main        # DATA/counts-as-percentages/raw_ctgov (outcome measures and metadata)
  python3 01_download_registry.py conditions  # DATA/counts-as-percentages/raw_ctgov_conditions (condition MeSH terms)
  python3 01_download_registry.py main --verify

The API serves the registry as of its data timestamp (https://clinicaltrials.gov/api/v2/version). Page tokens are
not stable across data releases, so a cache is either complete or is downloaded again from page 1. The analysis used
pages with data timestamp 2026-12-22T10:00:05 (manifest.tsv lists each page's SHA-256 of the uncompressed JSON).
Requests are spaced by 1.5 s, with exponential back-off on HTTP 429 and 5xx; other errors stop the download.
"""
import gzip
import hashlib
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

from common import RAW, RAW_COND

BASE = "https://clinicaltrials.gov/api/v2/studies"
FIELDS = {
    "main": ",".join([
        "protocolSection.identificationModule", "protocolSection.statusModule",
        "protocolSection.sponsorCollaboratorsModule.leadSponsor", "protocolSection.designModule.studyType",
        "protocolSection.designModule.phases", "protocolSection.conditionsModule",
        "derivedSection.conditionBrowseModule.browseBranches", "resultsSection.outcomeMeasuresModule",
        "protocolSection.referencesModule", "derivedSection.miscInfoModule"]),
    "conditions": "protocolSection.identificationModule.nctId,derivedSection.conditionBrowseModule",
}
OUT = {"main": RAW, "conditions": RAW_COND}
UA = "registry-qc-scan/1.0 (research; python-urllib)"


def get(params):
    url = BASE + "?" + urllib.parse.urlencode(params)
    delay = 5
    for attempt in range(8):
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept-Encoding": "gzip"})
        try:
            with urllib.request.urlopen(req, timeout=600) as r:
                raw = r.read()
                if r.headers.get("Content-Encoding") == "gzip":
                    raw = gzip.decompress(raw)
                return raw
        except urllib.error.HTTPError as e:
            if e.code == 429 or e.code >= 500:
                print(f"HTTP {e.code}; backing off {delay}s (attempt {attempt + 1})", flush=True)
                time.sleep(delay)
                delay = min(delay * 2, 300)
                continue
            raise
        except (urllib.error.URLError, TimeoutError) as e:
            print(f"network error {e}; backing off {delay}s", flush=True)
            time.sleep(delay)
            delay = min(delay * 2, 300)
    raise RuntimeError(f"giving up after repeated errors: {url}")


def verify(out):
    man = out / "manifest.tsv"
    if not man.exists():
        raise SystemExit(f"no manifest in {out}")
    rows = [line.rstrip("\n").split("\t") for line in open(man) if line.strip()]
    total = 0
    for r in rows:
        page, n, sha = int(r[0]), int(r[1]), r[4]
        fn = out / f"page_{page:05d}.json.gz"
        raw = gzip.open(fn).read()
        if hashlib.sha256(raw).hexdigest() != sha:
            raise SystemExit(f"SHA-256 mismatch for {fn}")
        d = json.loads(raw)
        if len(d["studies"]) != n:
            raise SystemExit(f"study count mismatch for {fn}")
        total += n
    last = json.loads(gzip.open(out / f"page_{len(rows):05d}.json.gz").read())
    if last.get("nextPageToken"):
        raise SystemExit(f"{out}: last cached page has a next-page token; the cache is incomplete")
    expected = int(rows[0][3])
    if total != expected:
        raise SystemExit(f"{out}: {total} studies cached, first page reported {expected}")
    print(f"verified {len(rows)} pages, {total} studies in {out}")


def download(kind):
    out = OUT[kind]
    out.mkdir(parents=True, exist_ok=True)
    if (out / "manifest.tsv").exists():
        n_rows = sum(1 for line in open(out / "manifest.tsv") if line.strip())
        n_pages = len(list(out.glob("page_*.json.gz")))
        if n_pages != n_rows:
            raise SystemExit(f"{out}: {n_pages} pages but {n_rows} manifest rows; remove the folder and re-run")
        print(f"have {n_pages} pages in {out} (SHA-256 checked by --verify in the scan job)")
        return
    if any(out.glob("page_*.json.gz")):
        raise SystemExit(f"{out} holds pages without a manifest; remove them and re-run")
    params = {"aggFilters": "results:with", "pageSize": 1000, "fields": FIELDS[kind], "countTotal": "true",
              "format": "json"}
    page, total, token, lines = 0, 0, None, []
    while True:
        p = dict(params)
        if token:
            p["pageToken"] = token
        raw = get(p)
        d = json.loads(raw)
        page += 1
        n = len(d.get("studies", []))
        total += n
        with gzip.GzipFile(out / f"page_{page:05d}.json.gz", "wb", mtime=0) as f:
            f.write(raw)
        lines.append(f"{page}\t{n}\t{total}\t{d.get('totalCount', '')}\t{hashlib.sha256(raw).hexdigest()}\n")
        print(f"page {page}: {n} studies (cumulative {total})", flush=True)
        token = d.get("nextPageToken")
        if not token:
            break
        time.sleep(1.5)
    with open(out / "manifest.tsv", "w") as f:
        f.writelines(lines)
    verify(out)


if __name__ == "__main__":
    kind = sys.argv[1]
    if "--verify" in sys.argv:
        verify(OUT[kind])
    else:
        download(kind)
