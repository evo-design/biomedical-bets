#!/usr/bin/env python3
"""Download the ClinicalTrials.gov records used by vegfr3-lymphoedema (API v2, https://clinicaltrials.gov/data-api/api).

    python3 analysis/vegfr3-lymphoedema/02_fetch_ctgov.py

Writes to ${BB_DATA:-data}/vegfr3-lymphoedema/ctgov/:
  search_<drug>.json   registry search per drug: randomised interventional studies with posted results whose
                       intervention matches the drug (CT.gov expands synonyms); the query is stored in the file
  studies/<NCT>.json.gz full study record for every trial returned by any search, and for NCT00827372
  manifest.json        API version and dataTimestamp of the download
Files that already exist are kept, so a second run does not query the API. Registry records change over time; the
dataTimestamp of our download is recorded in manifest.json. Network failures raise after retries.
"""
import gzip
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "vegfr3-lymphoedema" / "ctgov"
API = "https://clinicaltrials.gov/api/v2"
HEADERS = {"User-Agent": "research-script (python urllib)", "Accept": "application/json"}
# VEGFR3-active drugs whose arms define exposure in the trial pool (cabozantinib is handled as an exclusion, see 05).
DRUGS = ["sunitinib", "sorafenib", "pazopanib", "regorafenib", "axitinib", "lenvatinib", "fruquintinib", "tivozanib",
         "vandetanib", "nintedanib"]
EXTRA = ["NCT00827372"]  # pazopanib for arm lymphoedema after breast cancer (single arm, posted results)
FILTER = "AREA[DesignAllocation]RANDOMIZED AND AREA[HasResults]true"


def get(url, tries=6):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read()
        except Exception as e:  # retry transient network errors, then fail loudly
            print(f"warning: attempt {i + 1} failed for {url[:140]}: {e}", flush=True)
            if i == tries - 1:
                raise
            time.sleep(10 * (i + 1))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "studies").mkdir(exist_ok=True)
    man = OUT / "manifest.json"
    if not man.exists():
        man.write_text(json.dumps(json.loads(get(f"{API}/version")), indent=1) + "\n")
    print("manifest:", man.read_text().strip().replace("\n", " "))
    ncts = set(EXTRA)
    for d in DRUGS:
        f = OUT / f"search_{d}.json"
        if not f.exists():
            studies, token = [], None
            while True:
                q = {"query.intr": d, "filter.advanced": FILTER, "pageSize": 1000,
                     "fields": "NCTId,BriefTitle,InterventionName"}
                if token:
                    q["pageToken"] = token
                r = json.loads(get(f"{API}/studies?" + urllib.parse.urlencode(q)))
                studies += r["studies"]
                token = r.get("nextPageToken")
                if not token:
                    break
            f.write_text(json.dumps({"query.intr": d, "filter.advanced": FILTER, "studies": studies}, indent=1) + "\n")
        found = [s["protocolSection"]["identificationModule"]["nctId"] for s in json.loads(f.read_text())["studies"]]
        print(f"search {d}: {len(found)} trials", flush=True)
        ncts |= set(found)
    print(f"records to fetch: {len(ncts)}", flush=True)
    for nct in sorted(ncts):
        f = OUT / "studies" / f"{nct}.json.gz"
        if f.exists() and f.stat().st_size > 0:
            continue
        data = get(f"{API}/studies/{nct}")
        json.loads(data)  # fail loudly on a truncated record
        tmp = f.with_suffix(".part")
        tmp.write_bytes(gzip.compress(data, mtime=0))
        tmp.rename(f)
        time.sleep(0.3)
    print("done")


if __name__ == "__main__":
    main()
