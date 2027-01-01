#!/usr/bin/env python3
"""Fetch and cache the public Ensembl REST answers used by the DLK1 analysis (called by fetch_data.sh).

Pairwise linkage disequilibrium (r2, 1000 Genomes phase 3, European samples) between the lead of the strongest DLK1 cis
credible set in the UK Biobank Pharma Proteomics Project (Olink) and each other DLK1 lead, and between the SomaScan
lead and rs12882815. The rsIDs are those that FinnGen R12 prints at the lead positions; 04_dlk1.py checks that they
still match. Each answer is cached as JSON under DL/api/; existing files are kept.
"""
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

API = DATA / "dlk1-clock-age" / "dl" / "api"
API.mkdir(parents=True, exist_ok=True)
# UKB-PPP signal number (by credible-set log Bayes factor) -> rsID at the GRCh38 lead
OLINK = {1: "rs12881760", 2: "rs7144375", 3: "rs11160601", 4: "rs2400940", 5: "rs565833565", 6: "rs56227773",
         7: "rs28473022", 8: "rs12892787", 9: "rs12890947"}
SOMASCAN_LEAD = "rs12881545"
PAIRS = [(OLINK[1], rs) for k, rs in OLINK.items() if k > 1] + [(OLINK[1], SOMASCAN_LEAD), (SOMASCAN_LEAD, "rs12882815")]


def fetch(url, dest):
    if dest.exists() and dest.stat().st_size > 0:
        return
    for attempt in range(6):
        try:
            req = urllib.request.Request(url, headers={"Content-Type": "application/json", "User-Agent": "research-client"})
            with urllib.request.urlopen(req, timeout=60) as r:
                data = json.load(r)
            break
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and attempt < 5:
                time.sleep(5 * 2 ** attempt)
                continue
            raise
        except urllib.error.URLError:
            if attempt < 5:
                time.sleep(5 * 2 ** attempt)
                continue
            raise
    json.dump(data, open(dest, "w"), indent=1, sort_keys=True)
    print("cached", dest)
    time.sleep(0.3)


for a, b in PAIRS:
    fetch(f"https://rest.ensembl.org/ld/human/pairwise/{a}/{b}?population_name=1000GENOMES:phase_3:EUR;content-type=application/json",
          API / f"ld_{a}_{b}.json")
print("00_fetch_api.py: done")
