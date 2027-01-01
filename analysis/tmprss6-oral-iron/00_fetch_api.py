#!/usr/bin/env python3
"""Fetch and cache the public inputs of this analysis (called by fetch_data.sh).

Writes raw responses to DATA/tmprss6-oral-iron/dl/. Existing non-empty files are kept, so re-runs use the responses
retrieved on 25 December 2026. Network errors propagate after retries (no silent fallbacks).

  All of Us "All by All" public browser API (allbyall.researchallofus.org; summary statistics of the All of Us
    Curated Data Repository version 8): the full PheWAS record of rs855791 (chr22-37066896-A-G, short-read genome
    results, meta-analysis across ancestry groups) and the phenotype list with descriptions and case counts.
  Pan-UK Biobank (pan-ukb-us-east-1 public bucket): the phenotype manifest, and the rs855791 row (GRCh37
    22:37462936) of five flat files read by tabix over HTTPS, with each file's header line.
  FinnGen release 12 public bucket: the rs855791 row (GRCh38 22:37066896) of two endpoints read by tabix, and the
    endpoint manifest with case and control counts.
"""
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
import zlib

from common import (DL, AOU_VARIANT, B37, B38, PANUKB_BASE, PANUKB_FILES, PANUKB_MANIFEST, FINNGEN_BASE,
                    FINNGEN_ENDPOINTS)

UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
AOU = "https://allbyall.researchallofus.org/api"
TABIX = shutil.which("tabix") or os.path.join(os.path.dirname(sys.executable), "tabix")


def download(url, dest, headers=None, tries=6, raw=False):
    """Download url to DL/dest unless it exists (raw=True keeps compressed bytes as served)."""
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = dict(UA if not raw else {"User-Agent": UA["User-Agent"]}, **(headers or {}))
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=300) as r:
                body = r.read()
                if not raw and (r.headers.get("Content-Encoding") == "gzip"):
                    body = gzip.decompress(body)
            break
        except Exception as e:  # retry transient errors, then re-raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(5 * 2 ** k)
    if not body:
        raise RuntimeError(f"empty response from {url}")
    dest.write_bytes(body)
    print(f"got  {dest}", flush=True)
    time.sleep(0.5)
    return dest


def tabix_row(url, region, dest):
    """Rows of a remote bgzipped, tabix-indexed file in region, cached to DL/dest."""
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    if not os.path.exists(TABIX):
        raise RuntimeError("tabix not found (install htslib or put tabix on PATH)")
    dest.parent.mkdir(parents=True, exist_ok=True)
    for k in range(4):
        r = subprocess.run([TABIX, url, region], capture_output=True, text=True, cwd=dest.parent)
        if r.returncode == 0 and r.stdout.strip():
            break
        print(f"   retry {k + 1} tabix {url} {region}: rc {r.returncode} {r.stderr[:200]}", file=sys.stderr, flush=True)
        time.sleep(10 * 2 ** k)
    else:
        raise RuntimeError(f"tabix returned no rows for {url} {region}")
    dest.write_text(r.stdout)
    print(f"got  {dest}", flush=True)
    return dest


def header_line(url, dest):
    """First line of a remote bgzipped file (from its first 64 kB), cached to DL/dest."""
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": UA["User-Agent"], "Range": "bytes=0-65535"})
    with urllib.request.urlopen(req, timeout=300) as r:
        chunk = r.read()
    text = zlib.decompressobj(31).decompress(chunk).decode()
    line = text.split("\n", 1)[0]
    if "\t" not in line:
        raise RuntimeError(f"no header line in {url}")
    dest.write_text(line + "\n")
    print(f"got  {dest}", flush=True)
    return dest


# ---------------------------------------------------------------- All of Us
download(f"{AOU}/variants/associations/phewas/{AOU_VARIANT}/full?ancestry_group=meta&sequencing_type=genome",
         f"aou/phewas_{AOU_VARIANT}_genome_meta.json")
download(f"{AOU}/analyses?ancestry_group=meta", "aou/analyses_meta.json")

# ---------------------------------------------------------------- Pan-UK Biobank
download(PANUKB_MANIFEST, "panukb/phenotype_manifest.tsv.bgz", raw=True)
chrom, pos, ref, alt = B37
for f, _ in PANUKB_FILES:
    url = f"{PANUKB_BASE}{f}.tsv.bgz"
    header_line(url, f"panukb/{f}.header.tsv")
    tabix_row(url, f"{chrom}:{pos}-{pos}", f"panukb/{f}.rs855791.tsv")

# ---------------------------------------------------------------- FinnGen R12
download(f"{FINNGEN_BASE}finngen_R12_manifest.tsv", "finngen/finngen_R12_manifest.tsv")
chrom, pos, ref, alt = B38
for ep, _ in FINNGEN_ENDPOINTS:
    tabix_row(f"{FINNGEN_BASE}release/finngen_R12_{ep}.gz", f"{chrom}:{pos}-{pos}", f"finngen/{ep}.rs855791.tsv")
print("00_fetch_api.py: done", flush=True)
