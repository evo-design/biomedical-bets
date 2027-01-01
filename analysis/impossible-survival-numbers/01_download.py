#!/usr/bin/env python3
"""Step 1: download every ClinicalTrials.gov record with posted results (API v2).

The study search is paged with pageSize=1000 and at least 1 s between requests. The API data timestamp is read before
the first page and again after the last; the step stops with an error if it changed, because the pages would then mix
two versions of the registry. Each page is stored exactly as received (gzip-compressed) with the MD5 sum of the
uncompressed bytes and of the compressed file. A finished snapshot is never replaced, so re-runs use the same registry
data (API data timestamp 2026-12-28T10:00:05 for the results reported here); delete the snapshot directory to draw a
new one.

Output: DATA/impossible-survival-numbers/registry/<timestamp>/pages/page_NNNN.json.gz, manifest.json, MD5SUMS.
"""
import gzip
import hashlib
import json
import sys
import time

import requests

from common import D, REGISTRY

API = "https://clinicaltrials.gov/api/v2/studies"
VERSION = "https://clinicaltrials.gov/api/v2/version"
PARAMS = {"aggFilters": "results:with", "pageSize": 1000, "format": "json", "countTotal": "true"}
DELAY_S = 1.5


def get(url, params=None):
    for attempt in range(6):
        r = requests.get(url, params=params, timeout=600)
        if r.status_code in (429, 500, 502, 503, 504):
            wait = 30 * (attempt + 1)
            print(f"HTTP {r.status_code}; waiting {wait} s", flush=True)
            time.sleep(wait)
            continue
        r.raise_for_status()
        return r
    raise SystemExit(f"repeated errors from {url}")


def main():
    done = sorted(p for p in REGISTRY.glob("*") if (p / "manifest.json").exists())
    if done:
        print(f"snapshot {done[0]} exists; nothing to do")
        return
    v0 = get(VERSION).json()
    stamp = v0["dataTimestamp"]
    out = REGISTRY / stamp.replace(":", "")
    pages = out / "pages"
    pages.mkdir(parents=True, exist_ok=True)
    print(f"API {v0['apiVersion']}, data timestamp {stamp}", flush=True)
    token, k, rows, ncts, total = None, 0, [], [], None
    started = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    while True:
        p = dict(PARAMS)
        if token:
            p["pageToken"] = token
        time.sleep(DELAY_S)
        r = get(API, p)
        raw = r.content
        k += 1
        j = json.loads(raw)
        if total is None:
            total = j["totalCount"]
        ids = [s["protocolSection"]["identificationModule"]["nctId"] for s in j["studies"]]
        if not ids:
            raise SystemExit(f"page {k} has no studies")
        ncts += ids
        dest = pages / f"page_{k:04d}.json.gz"
        tmp = dest.with_suffix(".part")
        with gzip.open(tmp, "wb", compresslevel=6) as f:
            f.write(raw)
        tmp.rename(dest)
        rows.append(dict(page=k, file=dest.name, studies=len(ids), first=ids[0], last=ids[-1],
                         md5_raw=hashlib.md5(raw).hexdigest(), bytes_raw=len(raw),
                         md5_gz=hashlib.md5(dest.read_bytes()).hexdigest(), page_token=token or ""))
        print(f"page {k}: {len(ids)} studies, {len(raw) / 1e6:.1f} MB, total so far {len(ncts)} of {total}",
              flush=True)
        token = j.get("nextPageToken")
        if not token:
            break
    v1 = get(VERSION).json()
    if v1["dataTimestamp"] != stamp:
        raise SystemExit(f"data timestamp changed during the download: {stamp} -> {v1['dataTimestamp']}")
    if len(ncts) != total or len(set(ncts)) != total:
        raise SystemExit(f"downloaded {len(ncts)} records ({len(set(ncts))} distinct); totalCount {total}")
    man = dict(api_version=v0["apiVersion"], data_timestamp=stamp, endpoint=API, params=PARAMS, delay_s=DELAY_S,
               started=started, finished=time.strftime("%Y-%m-%dT%H:%M:%S%z"), total_count=total,
               studies=len(ncts), pages=rows)
    (out / "manifest.json").write_text(json.dumps(man, indent=1))
    with open(out / "MD5SUMS", "w") as f:
        for row in rows:
            f.write(f"{row['md5_gz']}  pages/{row['file']}\n")
    print(f"done: {len(ncts)} studies in {k} pages; snapshot {out}")


if __name__ == "__main__":
    sys.exit(main())
