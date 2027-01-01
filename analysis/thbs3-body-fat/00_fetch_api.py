#!/usr/bin/env python3
"""Fetch and cache the Genebass API responses used by this analysis (called by fetch_data.sh).

Genebass (main.genebass.org; Karczewski et al. 2022, Cell Genomics) serves gene-burden and single-variant results
from 394,841 UK Biobank exomes. Responses are written, decompressed, to DATA/thbs3-body-fat/dl/genebass/.
Existing non-empty files are kept, so re-runs use the responses retrieved on 25 December 2026. Network errors
propagate after retries.

  phenotypes                          phenotype table (descriptions, sample sizes)
  gene-qc/burden-set/pLoF             gene QC for every gene (cumulative allele frequency, keep flags)
  phewas/THBS3?burdenSet=...          THBS3 PheWAS for the pLoF, missense|LC and synonymous burden sets
  gene/THBS3/variant-qc               per-variant annotation (LOFTEE confidence, HGVS)
  gene/THBS3/variant-associations/..  per-variant results for the traits in common.VA_TRAITS
  analysis/<trait>/gene-manhattan     pLoF burden result of every gene for the traits in common.MANHATTAN
"""
import gzip
import json
import sys
import time
import urllib.parse
import urllib.request

from common import ENSG, GB, GENE, MANHATTAN, VA_TRAITS

API = "https://main.genebass.org/api"
UA = {"User-Agent": "Mozilla/5.0 (biomedical-bets-analysis)", "Accept-Encoding": "gzip"}


def fetch(path, dest, tries=6):
    dest = GB / dest
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}", flush=True)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = f"{API}/{path}"
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r:
                body = r.read()
            if body[:2] == b"\x1f\x8b":
                body = gzip.decompress(body)
            parsed = json.loads(body)
            break
        except Exception as e:  # retry transient network errors, then re-raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(10 * 2 ** k)
    if not parsed:
        raise RuntimeError(f"empty response from {url}")
    dest.write_bytes(body)
    print(f"got  {dest} ({len(body)} bytes)", flush=True)
    time.sleep(1)


fetch("phenotypes", "phenotypes.json")
fetch("gene-qc/burden-set/pLoF", "geneqc_pLoF.json")
for bs in ("pLoF", "missense|LC", "synonymous"):
    fetch(f"phewas/{ENSG}?burdenSet={urllib.parse.quote(bs)}", f"phewas_{GENE}_{bs.replace('|', '_')}.json")
fetch(f"gene/{ENSG}/variant-qc", f"vqc_{GENE}.json")
for a in VA_TRAITS.values():
    fetch(f"gene/{ENSG}/variant-associations/{urllib.parse.quote(a, safe='')}", f"va_{GENE}_{a}.json")
for a in MANHATTAN.values():
    fetch(f"analysis/{urllib.parse.quote(a, safe='')}/gene-manhattan?burdenSet=pLoF", f"manhattan/{a}.json")
print("00_fetch_api.py: done", flush=True)
