"""Cache the public web-API responses used by citrate-glucose-split (called by fetch_data.sh).

Genebass (UK Biobank exomes, SAIGE-GENE; main.genebass.org/api): gene PheWAS, pLoF burden set, for FAM234A, ANKH and
SLC13A5.
All of Us all-by-all (allbyall.researchallofus.org/api): gene PheWAS for the same genes (all annotations, all ancestry
groups and frequency cut-offs) and the list of analyses (descriptions, sample sizes).

Each response is written once under DATA/citrate-glucose-split/dl/api/ and never re-fetched while the file exists.
Errors are retried, then raised. The APIs are not versioned, so each cached file is compared with the md5 of the copy
the analysis used (fetched December 25, 2026); a mismatch is reported as a warning, since a changed response need not
change the values read from it (check_repro compares every number).
"""
import gzip
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "citrate-glucose-split" / "dl" / "api"
OUT.mkdir(parents=True, exist_ok=True)
GENES = {"FAM234A": "ENSG00000167930", "ANKH": "ENSG00000154122", "SLC13A5": "ENSG00000141485"}
MD5 = {"aou_analyses_meta.json": "fe131e8f2a8769f94490995fab79f583",
       "aou_phewas_ANKH.json": "da89db14230becc7e0877c482df87242",
       "aou_phewas_FAM234A.json": "36b769e99d139b83534fbc1ba329186b",
       "aou_phewas_SLC13A5.json": "e6728e7da8c9e19603d229caa298736f",
       "genebass_phewas_ANKH_pLoF.json": "5561350dfd385d8031659212d9eb801f",
       "genebass_phewas_FAM234A_pLoF.json": "aa4e631a1230881c29ca4bd9c499f584",
       "genebass_phewas_SLC13A5_pLoF.json": "002a426a12d675939a9f9584c0f7a7e4"}


def http(url):
    last = None
    for attempt in range(6):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept-Encoding": "gzip"})
            with urllib.request.urlopen(req, timeout=600) as r:
                data = r.read()
            while data[:2] == b"\x1f\x8b":  # some servers gzip the body more than once
                data = gzip.decompress(data)
            return json.loads(data)
        except (urllib.error.URLError, TimeoutError) as e:
            last = e
            print(f"  retry {attempt + 1} for {url}: {e!r}", file=sys.stderr)
            time.sleep(5 * 2 ** attempt)
    raise RuntimeError(f"request failed after retries: {url}: {last!r}")


def cache(name, url):
    p = OUT / name
    if p.exists() and p.stat().st_size > 0:
        print(f"have {p}")
    else:
        print(f"get  {url}")
        obj = http(url)
        p.write_text(json.dumps(obj, sort_keys=True) + "\n")
        time.sleep(1)
    got = hashlib.md5(p.read_bytes()).hexdigest()
    if got != MD5[name]:
        print(f"WARNING {p} has md5 {got}; the analysis used {MD5[name]} (the API response changed)", file=sys.stderr)


for g, ens in GENES.items():
    cache(f"genebass_phewas_{g}_pLoF.json", f"https://main.genebass.org/api/phewas/{ens}?burdenSet=pLoF")
for g, ens in GENES.items():
    cache(f"aou_phewas_{g}.json",
          f"https://allbyall.researchallofus.org/api/genes/phewas/{ens}?gene_contract=burden_direction_v1")
cache("aou_analyses_meta.json", "https://allbyall.researchallofus.org/api/analyses?ancestry_group=meta")
print("00_fetch_api.py: done")
