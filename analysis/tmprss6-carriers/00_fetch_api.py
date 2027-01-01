#!/usr/bin/env python3
"""Fetch and cache the public inputs of this analysis (called by fetch_data.sh).

Writes raw responses to DATA/tmprss6-carriers/dl/. Existing non-empty files are kept, so re-runs use the responses
retrieved on 25 December 2026. Network errors propagate after retries (no silent fallbacks).

  Genebass browser API (main.genebass.org), UK Biobank 394,841 exomes, gene TMPRSS6 (ENSG00000187045):
    - the phenotype list (case and control counts);
    - gene-burden results of the four variant sets for D50 and D64 (common.ANAEMIAS);
    - per-variant results (allele frequency in cases and controls) for D50 and D64, and per-variant effects on six
      red-cell indices (inverse-normal transformed);
    - the gene-burden PheWAS of the pLoF and synonymous sets (every phenotype);
    - the per-variant QC and annotation records (consequence, HGVS, homozygote counts).
  FinnGen R12 public summary statistics for D3_ANAEMIA_IRONDEF: the rows inside the TMPRSS6 gene, read by tabix
    over HTTPS (only the region and the index are downloaded).
  Ensembl REST (GRCh38): the TMPRSS6 gene record, and Variant Effect Predictor consequences of every FinnGen variant
    in the gene on the canonical transcript.
"""
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request

from common import DL, GENE, ANAEMIAS, RED_CELL, FINNGEN_URL

UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
GB = "https://main.genebass.org/api"
ENS = "https://rest.ensembl.org"


def fetch(url, dest, headers=None, data=None, tries=6):
    """Download url (POST if data is given) to DL/dest unless it exists; return the parsed JSON."""
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = dict(UA, **(headers or {}))
    for k in range(tries):
        try:
            body_in = None if data is None else json.dumps(data).encode()
            req = urllib.request.Request(url, data=body_in, headers=h)
            with urllib.request.urlopen(req, timeout=300) as r:
                body = r.read()
                if r.headers.get("Content-Encoding") == "gzip" or body[:2] == b"\x1f\x8b":
                    body = gzip.decompress(body)
            parsed = json.loads(body)
            break
        except Exception as e:  # retry transient errors, then re-raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(5 * 2 ** k)
    dest.write_bytes(body)
    print(f"got  {dest}", flush=True)
    time.sleep(0.5)
    return parsed


# ---------------------------------------------------------------- Genebass
fetch(f"{GB}/phenotypes", "genebass/phenotypes.json")
for aid, _ in ANAEMIAS:
    an = fetch(f"{GB}/gene/{GENE}/analysis/{aid}", f"genebass/analysis_{aid}.json")
    if not an:
        raise RuntimeError(f"Genebass returned no gene-burden rows for {aid}")
    va = fetch(f"{GB}/gene/{GENE}/variant-associations/{aid}", f"genebass/variants_{aid}.json")
    if not va:
        raise RuntimeError(f"Genebass returned no per-variant rows for {aid}")
for code, _ in RED_CELL:
    aid = f"continuous-{code}-both_sexes--irnt"
    if not fetch(f"{GB}/gene/{GENE}/variant-associations/{aid}", f"genebass/variants_{aid}.json"):
        raise RuntimeError(f"Genebass returned no per-variant rows for {aid}")
for bs in ("pLoF", "synonymous"):
    fetch(f"{GB}/phewas/{GENE}?burdenSet={urllib.parse.quote(bs)}", f"genebass/phewas_{bs}.json")
fetch(f"{GB}/gene/{GENE}/variant-qc", "genebass/variant_qc.json")

# ---------------------------------------------------------------- Ensembl gene record (coordinates for FinnGen)
g = fetch(f"{ENS}/lookup/id/{GENE}?expand=0", "ensembl/lookup_TMPRSS6.json", headers={"Content-Type": "application/json"})
fetch(f"{ENS}/info/software?", "ensembl/software.json", headers={"Content-Type": "application/json"})
region = f"{g['seq_region_name']}:{g['start']}-{g['end']}"

# ---------------------------------------------------------------- FinnGen R12 rows in the gene (tabix over HTTPS)
fg_out = DL / "finngen" / "R12_D3_ANAEMIA_IRONDEF_TMPRSS6.tsv"
if not (fg_out.exists() and fg_out.stat().st_size > 0):
    fg_out.parent.mkdir(parents=True, exist_ok=True)
    tabix = shutil.which("tabix") or os.path.join(os.path.dirname(sys.executable), "tabix")
    if not os.path.exists(tabix):
        raise RuntimeError("tabix not found (install htslib or put tabix on PATH)")
    # tabix stores the remote index in the working directory, so run it inside the download folder
    r = subprocess.run([tabix, "-h", FINNGEN_URL, region], check=True, capture_output=True, text=True,
                       cwd=fg_out.parent)
    lines = [l for l in r.stdout.splitlines() if l]
    if len(lines) < 2:
        raise RuntimeError(f"FinnGen tabix returned no rows for {region}")
    fg_out.write_text("\n".join(lines) + "\n")
    print(f"got  {fg_out} ({len(lines) - 1} rows)", flush=True)

# ---------------------------------------------------------------- Ensembl VEP on every FinnGen variant in the gene
rows = [l.rstrip("\n").split("\t") for l in fg_out.read_text().splitlines()[1:]]
vcf = [f"{c[0]} {c[1]} . {c[2]} {c[3]} . . ." for c in rows]
for i in range(0, len(vcf), 150):
    fetch(f"{ENS}/vep/homo_sapiens/region?canonical=1", f"ensembl/vep_finngen_{i // 150:02d}.json",
          headers={"Content-Type": "application/json", "Accept": "application/json"}, data={"variants": vcf[i:i + 150]})
print("00_fetch_api.py: done", flush=True)
