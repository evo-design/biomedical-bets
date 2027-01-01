#!/usr/bin/env python3
"""Download full ClinicalTrials.gov study records (API v2) for five brain-disease condition queries and one
intervention-name query used to check recall of the class rules.

    python3 analysis/amyloid-trial-terminations/01_fetch_ctgov.py

Every query is restricted to interventional Phase 1, 2 or 3 studies (any recruitment status). Pages are written as
gzipped JSON to $BB_DATA/amyloid-trial-terminations/ctgov/<disease>/page_NNNN.json.gz together with manifest.json
(API version, dataTimestamp, query, record count, access time). A disease whose manifest exists is skipped, so a second
run does not query the API again. Failures raise; nothing is silently skipped.
"""
import datetime
import gzip
import json
import shutil
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "amyloid-trial-terminations" / "ctgov"
API = "https://clinicaltrials.gov/api/v2"
FILTER = "AREA[StudyType]INTERVENTIONAL AND (AREA[Phase]PHASE1 OR AREA[Phase]PHASE2 OR AREA[Phase]PHASE3)"
# condition queries (query.cond), one per disease group
COND = {
    "Alzheimers": '"Alzheimer Disease" OR "Alzheimer\'s Disease"',
    "Parkinsons": '"Parkinson Disease" OR "Parkinson\'s Disease"',
    "ALS": '"Amyotrophic Lateral Sclerosis"',
    "Huntingtons": '"Huntington Disease" OR "Huntington\'s Disease"',
    "Genetic_Epilepsy_Neurogenetic": ('"Dravet Syndrome" OR "SCN1A" OR "KCNQ2" OR "Tuberous Sclerosis" OR '
                                      '"Angelman Syndrome" OR "CDKL5" OR "Spinal Muscular Atrophy"'),
}
# recall check: the class drugs searched by intervention name, Phase 2 or 3 only, any condition
DRUGCHECK_INTR = ("aducanumab OR BIIB037 OR lecanemab OR BAN2401 OR donanemab OR LY3002813 OR gantenerumab OR "
                  "RO4909832 OR solanezumab OR LY2062430 OR crenezumab OR RG7412 OR bapineuzumab OR AAB-001 OR "
                  "ponezumab OR PF-04360365 OR remternetug OR LY3372993 OR trontinemab OR verubecestat OR MK-8931 OR "
                  "lanabecestat OR AZD3293 OR LY3314814 OR atabecestat OR JNJ-54861911 OR elenbecestat OR E2609 OR "
                  "umibecestat OR CNP520 OR semagacestat OR LY450139 OR avagacestat OR BMS-708163 OR LY2886721 OR "
                  "LY3202626 OR tarenflurbil OR MPC-7869 OR EVP-0962 OR CHF5074")
DRUGCHECK_FILTER = "AREA[StudyType]INTERVENTIONAL AND (AREA[Phase]PHASE2 OR AREA[Phase]PHASE3)"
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


def fetch(name, cond=None, intr=None, filt=FILTER):
    dest = OUT / name
    if (dest / "manifest.json").exists():
        print(f"{name}: cached ({dest})")
        return
    tmp = OUT / f".{name}.partial"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    version = json.loads(get(f"{API}/version"))
    accessed = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    token, page, n, total = None, 0, 0, None
    while True:
        params = {"filter.advanced": filt, "pageSize": str(PAGE_SIZE), "format": "json", "countTotal": "true"}
        if cond:
            params["query.cond"] = cond
        if intr:
            params["query.intr"] = intr
        if token:
            params["pageToken"] = token
        d = json.loads(get(f"{API}/studies?" + urllib.parse.urlencode(params)))
        if total is None:
            total = d.get("totalCount")
        studies = d.get("studies", [])
        with gzip.open(tmp / f"page_{page:04d}.json.gz", "wt") as f:
            json.dump(studies, f)
        n += len(studies)
        page += 1
        token = d.get("nextPageToken")
        if not token:
            break
        time.sleep(0.3)
    if total is not None and n != total:
        raise RuntimeError(f"{name}: fetched {n} records but the API reported {total}")
    if n == 0:
        raise RuntimeError(f"{name}: query returned no records")
    manifest = {"disease": name, "query.cond": cond, "query.intr": intr, "filter.advanced": filt, "n_records": n,
                "pages": page,
                "api_version": version.get("apiVersion"), "dataTimestamp": version.get("dataTimestamp"),
                "accessed_utc": accessed}
    (tmp / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    if dest.exists():
        shutil.rmtree(dest)
    tmp.rename(dest)
    print(f"{name}: {n} records, dataTimestamp {manifest['dataTimestamp']}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name, cond in COND.items():
        fetch(name, cond=cond)
    fetch("drugcheck", intr=DRUGCHECK_INTR, filt=DRUGCHECK_FILTER)


if __name__ == "__main__":
    main()
