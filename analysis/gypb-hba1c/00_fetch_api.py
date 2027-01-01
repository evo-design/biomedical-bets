#!/usr/bin/env python3
"""Fetch and cache the public web-API responses used by this analysis (called by fetch_data.sh).

Writes raw JSON responses to DATA/gypb-hba1c/dl/api/. Existing non-empty files are kept, so the analysis re-runs on
the responses retrieved in December 2026. Network errors propagate (no silent fallbacks).

  - Ensembl REST: pairwise linkage disequilibrium (r squared, D') in 1000 Genomes phase 3 between rs7679687 and the
    published lead of the same HbA1c signal (rs13134327) and the GYPB missense variant p.Thr48Met (rs7683365, the
    S/s blood-group antigen), in all European-ancestry samples (EUR), Utah residents of northern and western European
    ancestry (CEU), British (GBR) and Finnish (FIN) samples; and the Ensembl release number.
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "gypb-hba1c" / "dl" / "api"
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
for other in ("rs13134327", "rs7683365"):
    for pop in ("EUR", "CEU", "GBR", "FIN"):
        d = fetch(f"{E}/ld/human/pairwise/rs7679687/{other}?population_name=1000GENOMES:phase_3:{pop}"
                  f";content-type=application/json", f"ensembl/ld_rs7679687_{other}_{pop}.json")
        if not d:
            raise RuntimeError(f"Ensembl LD returned no rows for rs7679687-{other} in {pop}")
