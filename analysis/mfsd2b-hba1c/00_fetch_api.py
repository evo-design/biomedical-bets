#!/usr/bin/env python3
"""Fetch and cache the public web-API responses used by this analysis (called by fetch_data.sh).

Writes raw JSON responses to DATA/mfsd2b-hba1c/dl/api/. Existing non-empty files are kept, so the analysis re-runs on
the responses retrieved in December 2026. Network errors propagate (no silent fallbacks).

  - Ensembl REST: pairwise linkage disequilibrium (r squared, D') in 1000 Genomes phase 3 between rs145091408 and two
    other tags of the same haplotype (rs11887523, MFSD2B p.A60T; rs114686503), in all African-ancestry samples (AFR),
    Yoruba (YRI) and African Americans in the southwestern USA (ASW); and the Ensembl release number.
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "mfsd2b-hba1c" / "dl" / "api"
UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Content-Type": "application/json"}


def fetch(url, dest, tries=6):
    """Download url to dest unless dest exists; return the parsed JSON."""
    dest = OUT / dest
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                body = r.read()
            break
        except Exception as e:  # retry transient errors, then re-raise the last one
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(5 * 2 ** k)
    parsed = json.loads(body)
    if isinstance(parsed, dict) and parsed.get("error"):
        raise RuntimeError(f"{url}: {parsed['error']}")
    dest.write_bytes(body)
    print(f"got  {dest}", flush=True)
    time.sleep(0.5)
    return parsed


E = "https://rest.ensembl.org"
fetch(f"{E}/info/data/?content-type=application/json", "ensembl/info_data.json")
for other in ("rs11887523", "rs114686503"):
    for pop in ("AFR", "YRI", "ASW"):
        d = fetch(f"{E}/ld/human/pairwise/rs145091408/{other}?population_name=1000GENOMES:phase_3:{pop}"
                  f";content-type=application/json", f"ensembl/ld_rs145091408_{other}_{pop}.json")
        if not d:
            raise RuntimeError(f"Ensembl LD returned no rows for rs145091408-{other} in {pop}")
