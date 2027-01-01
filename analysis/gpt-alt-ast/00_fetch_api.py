#!/usr/bin/env python3
"""Fetch and cache the public web-API responses used by this analysis (called by fetch_data.sh).

Writes raw JSON responses to DATA/gpt-alt-ast/dl/api/. Existing non-empty files are kept, so the analysis re-runs on
the responses retrieved in December 2026. Network errors propagate (no silent fallbacks).

  - Ensembl REST: pairwise linkage disequilibrium (r squared, D') in 1000 Genomes phase 3 between rs73716220 and
    rs201082887 (the MVP lead at the locus) and rs2721150 (an African-ancestry ALT lead near GPT in another study), in
    all African-ancestry samples (AFR), Yoruba (YRI) and African Americans in the southwestern USA (ASW); and the
    Ensembl release number.
  - gnomAD GraphQL API: allele counts of rs73716220 (8-144493557-G-A) by genetic ancestry group in gnomAD v4 genomes.
"""
import json
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = DATA / "gpt-alt-ast" / "dl" / "api"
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
for other in ("rs201082887", "rs2721150"):
    for pop in ("AFR", "YRI", "ASW"):
        d = fetch(f"{E}/ld/human/pairwise/rs73716220/{other}?population_name=1000GENOMES:phase_3:{pop}"
                  f";content-type=application/json", f"ensembl/ld_rs73716220_{other}_{pop}.json")
        if not d:
            raise RuntimeError(f"Ensembl LD returned no rows for rs73716220-{other} in {pop}")

# gnomAD v4 genomes (POST GraphQL; cached like the GET responses)
GQ = ('{ variant(variantId: "8-144493557-G-A", dataset: gnomad_r4) { variant_id rsids '
      'genome { ac an populations { id ac an } } } }')
dest = OUT / "gnomad" / "rs73716220_r4.json"
if not (dest.exists() and dest.stat().st_size > 0):
    dest.parent.mkdir(parents=True, exist_ok=True)
    for k in range(6):
        try:
            req = urllib.request.Request("https://gnomad.broadinstitute.org/api", data=json.dumps({"query": GQ}).encode(),
                                         headers=UA)
            with urllib.request.urlopen(req, timeout=120) as r:
                body = r.read()
            break
        except Exception as e:
            if k == 5:
                raise
            print(f"   retry {k + 1} for gnomAD: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(5 * 2 ** k)
    parsed = json.loads(body)
    if parsed.get("errors") or not parsed["data"]["variant"]:
        raise RuntimeError(f"gnomAD: {parsed}")
    dest.write_bytes(body)
    print(f"got  {dest}", flush=True)
