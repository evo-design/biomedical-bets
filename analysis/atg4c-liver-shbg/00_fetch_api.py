#!/usr/bin/env python3
"""Fetch and cache the Genebass API responses used by this analysis (called by fetch_data.sh).

Genebass (main.genebass.org; Karczewski et al. 2022, Cell Genomics) serves gene-burden and single-variant results
from 394,841 UK Biobank exomes. Responses are written, decompressed, to DATA/atg4c-liver-shbg/dl/genebass/.
Existing non-empty files are kept, so re-runs use the responses retrieved on 25 December 2026. Network errors
propagate after retries. The API has no version tag, so each response is compared with the sha256 of the copy used
for the page (also listed in the README), and a mismatch prints a warning that the numbers may change.

  phenotypes                          phenotype table (descriptions, categories, sample sizes)
  gene-qc/burden-set/pLoF             gene QC for every gene (cumulative allele frequency)
  phewas/ATG4C?burdenSet=pLoF         ATG4C pLoF burden PheWAS
  gene/ATG4C/variant-qc               per-variant annotation (LOFTEE confidence, HGVS)
  gene/ATG4C/variant-associations/..  per-variant results for AST, SHBG and ALP
"""
import gzip
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request

from common import ENSG, GB, GENE, VA_TRAITS

API = "https://main.genebass.org/api"
# sha256 of the decompressed responses retrieved on 25 December 2026 (the copies behind numbers.json)
SHA256 = {
    "phenotypes.json": "2068770e07db3061ec01c4d79aa6fd359bedc97756e5d370cf37f9404323af1e",
    "geneqc_pLoF.json": "2159099c1b49988663514c2297e7a6d9af8af600ec87c30ebbf6a34a7bcb5dd9",
    "phewas_ATG4C_pLoF.json": "3cc7a525d9c1646ff4ee6e8c32058086ea045ccabaeb00f8470131c7eda96387",
    "vqc_ATG4C.json": "87e073129e5e5d107c8c4bbb65695feb82c5dfa5debf32df4f60311923c4eaf7",
    "va_ATG4C_continuous-30650-both_sexes--irnt.json": "1b757f6a5b739d96a2e3bb4a773e05fba73d0f1285b23551dbe7bde891af993f",
    "va_ATG4C_continuous-30830-both_sexes--irnt.json": "f2e5ee79b104aa292aed0e292c8eee8937de7ecf4d8add713365e0f6fac28dfa",
    "va_ATG4C_continuous-30610-both_sexes--irnt.json": "5139bbdc0ff38c93bac134fe843bbb2b662d6c1bb12c64f2950f6b656b24608b",
}
UA = {"User-Agent": "Mozilla/5.0 (biomedical-bets-analysis)", "Accept-Encoding": "gzip"}


def check_sha(dest):
    want = SHA256.get(dest.name)
    if want is None:
        raise KeyError(f"no recorded sha256 for {dest.name}")
    got = hashlib.sha256(dest.read_bytes()).hexdigest()
    if got != want:
        print(f"WARNING: {dest.name} sha256 {got} differs from the response used for the page ({want}); "
              "Genebass may have been updated and the numbers may change", file=sys.stderr, flush=True)


def fetch(path, dest, tries=6):
    dest = GB / dest
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}", flush=True)
        check_sha(dest)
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
    check_sha(dest)
    time.sleep(1)


fetch("phenotypes", "phenotypes.json")
fetch("gene-qc/burden-set/pLoF", "geneqc_pLoF.json")
fetch(f"phewas/{ENSG}?burdenSet=pLoF", f"phewas_{GENE}_pLoF.json")
fetch(f"gene/{ENSG}/variant-qc", f"vqc_{GENE}.json")
for a in VA_TRAITS.values():
    fetch(f"gene/{ENSG}/variant-associations/{urllib.parse.quote(a, safe='')}", f"va_{GENE}_{a}.json")
print("00_fetch_api.py: done", flush=True)
