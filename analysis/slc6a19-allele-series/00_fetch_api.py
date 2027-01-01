#!/usr/bin/env python3
"""Fetch and cache the public web-API responses used by this analysis (called by fetch_data.sh).

Writes raw responses to DATA/slc6a19-allele-series/dl/api/. Existing non-empty files are kept, so re-runs use the
responses retrieved on 24 December 2026. Network errors propagate after retries (no silent fallbacks).

  All of Us "All by All" public browser API (allbyall.researchallofus.org; public summary statistics from the
  All of Us Curated Data Repository version 8, February 2025 data release, loaded into the browser on 13 March 2026),
  exome results, ancestry meta-analysis:
    - every SLC6A19 variant's result for red-cell distribution width (phenotype 3019897) and serum creatinine
      (3016723), from the gene endpoint;
    - the full PheWAS record of D173N, of the SLC12A7 variant rs111910553 (short-read genome results, as it is
      intronic) and of every candidate pool variant, which carry the two quality flags (hq_exp_ac, hq_pheno);
    - SLC6A19 gene-burden results.
  Genebass (main.genebass.org), UK Biobank 394,841 exomes:
    - SLC6A19 gene-burden PheWAS for the pLoF and missense|LC sets;
    - per-variant results for red-cell distribution width (30070), creatinine (30700) and cystatin C (30720),
      inverse-normal transformed, and the per-variant QC and annotation records.
  Ensembl REST: pairwise linkage disequilibrium of rs121434346 and rs111910553 in 1000 Genomes phase 3 Europeans,
    the two variant records, and the protein-coding genes in chr5:1.03-1.24 Mb (GRCh38) for the locus schematic.
"""
import gzip
import json
import sys
import time
import urllib.parse
import urllib.request

from slc_common import API, GENE, LEAD, TAG, AOU_PHENO, MAX_AF, classify

UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
AOU = "https://allbyall.researchallofus.org/api"
GB = "https://main.genebass.org/api"


def fetch(url, dest, headers=None, tries=7):
    """Download url to API/dest unless it exists; return the parsed JSON."""
    dest = API / dest
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = dict(UA, **(headers or {}))
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=h)
            with urllib.request.urlopen(req, timeout=300) as r:
                body = r.read()
                if r.headers.get("Content-Encoding") == "gzip" or body[:2] == b"\x1f\x8b":
                    body = gzip.decompress(body)
            parsed = json.loads(body)
            break
        except Exception as e:  # retry transient errors (the All of Us API rate-limits), then re-raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(5 * 2 ** k)
    dest.write_bytes(body)
    print(f"got  {dest}", flush=True)
    time.sleep(0.8)
    return parsed


def rows(j):
    return j["data"] if isinstance(j, dict) else j


# ---------------------------------------------------------------- All of Us, gene endpoint per phenotype
genes = {}
for ph in AOU_PHENO:
    j = fetch(f"{AOU}/variants/associations/gene/{GENE}?analysis_id={ph}&ancestry_group=meta&sequencing_type=exome",
              f"aou/gene_{GENE}_{ph}_exome.json")
    genes[ph] = rows(j)
    if not genes[ph]:
        raise RuntimeError(f"All of Us gene endpoint returned no variants for phenotype {ph}")

# Candidate pool variants: canonical-transcript coding variants below the frequency cap with at least 5 alleles in the
# RDW analysis (the pool rule itself, AC >= 20 and both quality flags, is applied in 01_variants.py).
cand = set()
for z in genes["3019897"]:
    cls = classify(z.get("hgvsc"), z.get("hgvsp"))
    if cls in ("missense", "pLoF", "inframe", "synonymous") and (z.get("af") or 1) < MAX_AF \
            and (z.get("association_ac") or 0) >= 5:
        cand.add(z["variant_id"].replace("chr", ""))
cand.add(LEAD)
print(f"All of Us candidate variants for quality flags: {len(cand)}", flush=True)
for v in sorted(cand):
    fetch(f"{AOU}/variants/associations/phewas/{v}/full?ancestry_group=meta&sequencing_type=exome",
          f"aou/phewas/{v}_exome.json")
# SLC12A7 intronic variant: short-read genome results (the exome results do not include it); D173N for comparison
for v in (TAG, LEAD):
    fetch(f"{AOU}/variants/associations/phewas/{v}/full?ancestry_group=meta&sequencing_type=genome",
          f"aou/phewas/{v}_genome.json")
fetch(f"{AOU}/genes/phewas/{GENE}?gene_contract=burden_direction_v1", f"aou/gene_burden_{GENE}.json")

# ---------------------------------------------------------------- Genebass
for bs in ("pLoF", "missense|LC"):
    fetch(f"{GB}/phewas/{GENE}?burdenSet={urllib.parse.quote(bs)}",
          f"genebass/phewas_{GENE}_{bs.replace('|', '_')}.json")
for code in ("30070", "30700", "30720"):
    fetch(f"{GB}/gene/{GENE}/variant-associations/continuous-{code}-both_sexes--irnt",
          f"genebass/variants_{GENE}_{code}.json")
fetch(f"{GB}/gene/{GENE}/variant-qc", f"genebass/variant_qc_{GENE}.json")

# ---------------------------------------------------------------- Ensembl REST: linkage disequilibrium
for pop in ("EUR", "GBR"):
    fetch(f"https://rest.ensembl.org/ld/human/pairwise/rs121434346/rs111910553?population_name=1000GENOMES:phase_3:{pop}",
          f"ensembl/ld_rs121434346_rs111910553_{pop}.json", headers={"Content-Type": "application/json"})
fetch("https://rest.ensembl.org/info/software?", "ensembl/software.json", headers={"Content-Type": "application/json"})
for rs in ("rs121434346", "rs111910553"):
    fetch(f"https://rest.ensembl.org/variation/human/{rs}?", f"ensembl/variation_{rs}.json",
          headers={"Content-Type": "application/json"})
# protein-coding genes in the window drawn in the locus schematic (GRCh38)
fetch("https://rest.ensembl.org/overlap/region/human/5:1030000-1240000?feature=gene;biotype=protein_coding",
      "ensembl/genes_chr5_1030000_1240000.json", headers={"Content-Type": "application/json"})
print("00_fetch_api.py: done", flush=True)
