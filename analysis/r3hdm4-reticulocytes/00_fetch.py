#!/usr/bin/env python3
"""Fetch and cache the public inputs of r3hdm4-reticulocytes (called by fetch_data.sh).

Writes raw responses to DATA/r3hdm4-reticulocytes/dl/. Existing non-empty files are kept, so a second run downloads
nothing. Network errors propagate after retries (no silent fallbacks).

  Genebass browser API (main.genebass.org; UK Biobank 394,841 exomes, gene-burden and single-variant results):
    - gene-burden PheWAS for the pLoF burden set of R3HDM4, ANK1 and SPTB (all phenotypes; the analysis reads the
      blood-count and biochemistry rows);
    - per-variant QC/annotation records of R3HDM4 and its per-variant results for reticulocyte percentage (field 30240),
      immature reticulocyte fraction (30280) and high light scatter reticulocyte percentage (30290), inverse-normal
      transformed, both sexes.
  FinnGen release 12 public lab-value GWAS, reticulocyte percentage (OMOP 3027945): rows inside the R3HDM4 gene,
    read by remote tabix from storage.googleapis.com/finngen-public-data-r12/.
  Ensembl REST: the R3HDM4 gene record (GRCh38 coordinates) and VEP consequences of every FinnGen variant in the gene.
"""
import gzip
import json
import os
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "r3hdm4-reticulocytes" / "dl"
DL.mkdir(parents=True, exist_ok=True)
GB = "https://main.genebass.org/api"
UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
GENES = {"R3HDM4": "ENSG00000198858", "ANK1": "ENSG00000029534", "SPTB": "ENSG00000070182"}
VA_TRAITS = ["30240", "30280", "30290"]
FG_PHENO = "3027945"


def fetch(url, name, data=None, headers=None, tries=6):
    """Download url to DL/name unless it exists; return the parsed JSON."""
    fp = DL / name
    if fp.exists() and fp.stat().st_size > 0:
        return json.loads(fp.read_text())
    h = dict(UA, **(headers or {}))
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
            with urllib.request.urlopen(req, timeout=900) as r:
                body = r.read()
            if body[:2] == b"\x1f\x8b":
                body = gzip.decompress(body)
            parsed = json.loads(body)
            break
        except Exception as e:  # retry transient errors, then re-raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(10 * 2 ** k)
    fp.write_bytes(body)
    print(f"got  {fp}", flush=True)
    time.sleep(1)
    return parsed


# ------------------------------------------------------------------ Genebass
for sym, ens in GENES.items():
    fetch(f"{GB}/phewas/{ens}?burdenSet=pLoF", f"gb_phewas_{sym}_pLoF.json")
ens = GENES["R3HDM4"]
fetch(f"{GB}/gene/{ens}/variant-qc", "gb_vqc_R3HDM4.json")
for t in VA_TRAITS:
    an = f"continuous-{t}-both_sexes--irnt"
    va = fetch(f"{GB}/gene/{ens}/variant-associations/{an}", f"gb_va_R3HDM4_{an}.json")
    if not va:
        raise RuntimeError(f"Genebass returned no variant associations for R3HDM4 {an}")

# ------------------------------------------------------------------ Ensembl gene record
gi = fetch(f"https://rest.ensembl.org/lookup/id/{ens}?content-type=application/json", "ens_lookup_R3HDM4.json")
chrom, start, end = str(gi["seq_region_name"]), int(gi["start"]), int(gi["end"])

# ------------------------------------------------------------------ FinnGen R12 rows in the gene (remote tabix)
fg_fp = DL / f"finngen_R12_{FG_PHENO}_R3HDM4.tsv"
if not (fg_fp.exists() and fg_fp.stat().st_size > 0):
    import pysam
    url = f"https://storage.googleapis.com/finngen-public-data-r12/lab_values/summary_stats/finngen_R12_{FG_PHENO}.gz"
    tbi_dir = DL / "tbi"
    tbi_dir.mkdir(exist_ok=True)
    cwd = os.getcwd()
    os.chdir(tbi_dir)  # pysam caches the remote index in the working directory
    try:
        tb = pysam.TabixFile(url)
        header = tb.header[-1].lstrip("#").split("\t") if tb.header else None
        recs = list(tb.fetch(chrom, start - 1, end))
    finally:
        os.chdir(cwd)
    if not recs:
        raise RuntimeError(f"no FinnGen rows in {chrom}:{start}-{end}")
    cols = ["chrom", "pos", "ref", "alt", "pval", "mlogp", "beta", "sebeta", "af_alt"]
    with open(fg_fp, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in recs:
            f.write("\t".join(r.split("\t")[:9]) + "\n")
    print(f"got  {fg_fp} ({len(recs)} rows; header {header})", flush=True)

# ------------------------------------------------------------------ VEP consequences of the FinnGen variants
vep_fp = DL / "vep_R3HDM4.json"
if not (vep_fp.exists() and vep_fp.stat().st_size > 0):
    rows = [l.rstrip("\n").split("\t") for l in open(fg_fp)][1:]
    allv = sorted({f"{r[0]} {r[1]} . {r[2]} {r[3]} . . ." for r in rows})
    vep = []
    for i in range(0, len(allv), 200):
        body = json.dumps({"variants": allv[i:i + 200], "canonical": 1}).encode()
        part = fetch("https://rest.ensembl.org/vep/homo_sapiens/region", f"vep_R3HDM4_part{i // 200}.json", data=body,
                     headers={"Content-Type": "application/json", "Accept": "application/json"})
        vep += part
    vep_fp.write_text(json.dumps(vep))
    print(f"got  {vep_fp} ({len(vep)} records)", flush=True)
print("00_fetch.py: done")
