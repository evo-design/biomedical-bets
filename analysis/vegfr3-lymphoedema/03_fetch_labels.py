#!/usr/bin/env python3
"""Download current US prescribing information for the drugs in the label check (openFDA drug label API,
https://open.fda.gov/apis/drug/label/).

    python3 analysis/vegfr3-lymphoedema/03_fetch_labels.py

For each brand name below, all openFDA label records with that brand name are saved to
${BB_DATA:-data}/vegfr3-lymphoedema/labels/<brand>.json (the API keeps the latest version of each label set).
Rapamune (sirolimus) is not indexed under its brand name, so its new drug application (NDA021083) is queried.
Files that already exist are kept. The download date and the API's last_updated stamp are in each file's "meta".
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "vegfr3-lymphoedema" / "labels"
HEADERS = {"User-Agent": "research-script (python urllib)", "Accept": "application/json"}
# Brand-name (new drug application) labels: the eleven VEGFR3-active drugs, then the positive controls.
BRANDS = {
    "sunitinib": ["SUTENT"], "sorafenib": ["NEXAVAR"], "pazopanib": ["VOTRIENT"], "axitinib": ["INLYTA"],
    "lenvatinib": ["LENVIMA"], "regorafenib": ["STIVARGA"], "nintedanib": ["OFEV"], "fruquintinib": ["FRUZAQLA"],
    "tivozanib": ["FOTIVDA"], "vandetanib": ["CAPRELSA"], "cabozantinib": ["CABOMETYX", "COMETRIQ"],
    "selpercatinib": ["RETEVMO"], "pralsetinib": ["GAVRETO"], "dasatinib": ["SPRYCEL"], "sirolimus": ["NDA021083"],
    "everolimus": ["AFINITOR", "ZORTRESS"],
}


def get(url, tries=6):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except Exception as e:  # retry transient network errors, then fail loudly
            print(f"warning: attempt {i + 1} failed for {url[:140]}: {e}", flush=True)
            if i == tries - 1:
                raise
            time.sleep(10 * (i + 1))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for drug, brands in BRANDS.items():
        for b in brands:
            f = OUT / f"{b}.json"
            if f.exists() and f.stat().st_size > 0:
                continue
            field = "application_number" if b.startswith("NDA") else "brand_name"
            q = urllib.parse.urlencode({"search": f'openfda.{field}:"{b}"', "limit": 100})
            d = json.loads(get(f"https://api.fda.gov/drug/label.json?{q}"))
            d["meta"]["downloaded"] = time.strftime("%Y-%m-%d")
            f.write_text(json.dumps(d, indent=1, sort_keys=True) + "\n")
            print(f"{drug} {b}: {len(d['results'])} label records", flush=True)
            time.sleep(0.5)
    print("done")


if __name__ == "__main__":
    main()
