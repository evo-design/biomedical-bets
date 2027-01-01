#!/usr/bin/env python3
"""Fetch and cache the public inputs of this analysis (called by fetch_data.sh).

Writes raw responses to DATA/tada1-platelets/dl/. Existing non-empty files are kept, so re-runs use the responses
retrieved on 25 December 2026. Network errors propagate after retries (no silent fallbacks).

  Genebass (main.genebass.org; UK Biobank 394,841 exomes):
    - TADA1 gene-burden PheWAS for the predicted loss-of-function (pLoF) set;
    - per-variant results for platelet count (field 30080), mean platelet volume (30100) and platelet distribution
      width (30110), inverse-normal transformed, both sexes;
    - per-variant QC and annotation records (consequence, LOFTEE call).
  gnomAD GraphQL API (gnomad.broadinstitute.org), dataset gnomad_r4: exome and genome allele counts by genetic
    ancestry group for p.Arg200Ter and p.Asp21GlyfsTer9.
  FinnGen release 12 public summary statistics: platelet count (Kanta laboratory value 3007461), rows in the TADA1
    gene span, read by remote tabix from storage.googleapis.com/finngen-public-data-r12.
  International Mouse Phenotyping Consortium (IMPC) statistical results for Tada1 (EBI SOLR).
  Ensembl REST: the canonical TADA1 transcript record (translation length, for the protein schematic).
  All of Us "All by All" public browser API (allbyall.researchallofus.org; public summary statistics from the
    All of Us Curated Data Repository version 8): TADA1 gene-burden PheWAS (burden_direction_v1) and the metadata of
    the mean platelet volume (3043111) and platelet count (3024929) analyses. No individual-level data are used.
"""
import gzip
import json
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request

from common import DL, GENE, TRANSCRIPT, CHROM, START, END, GNOMAD_VARIANTS, VARIANT_FIELDS, AOU_ANALYSES

UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
GB = "https://main.genebass.org/api"
FG = "https://storage.googleapis.com/finngen-public-data-r12/lab_values/summary_stats/finngen_R12_3007461.gz"
TABIX = os.environ.get("TABIX", "tabix")


def fetch(url, dest, data=None, headers=None, tries=6):
    """Download url (POST if data is given) to DL/dest unless it exists; return the parsed JSON."""
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    h = dict(UA, **(headers or {}))
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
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
j = fetch(f"{GB}/phewas/{GENE}?burdenSet=pLoF", f"genebass/phewas_{GENE}_pLoF.json")
if not j.get("phewas"):
    raise RuntimeError("Genebass PheWAS returned no rows")
for code in VARIANT_FIELDS:
    v = fetch(f"{GB}/gene/{GENE}/variant-associations/continuous-{code}-both_sexes--irnt",
              f"genebass/variants_{GENE}_{code}.json")
    if not v:
        raise RuntimeError(f"Genebass variant associations empty for field {code}")
fetch(f"{GB}/gene/{GENE}/variant-qc", f"genebass/variant_qc_{GENE}.json")

# ---------------------------------------------------------------- gnomAD (v4 exomes and genomes)
Q = """query ($v: String!) { variant(variantId: $v, dataset: gnomad_r4) { variant_id rsids
  exome { ac an af homozygote_count populations { id ac an } }
  genome { ac an af populations { id ac an } }
  transcript_consequences { gene_symbol hgvsp major_consequence lof lof_filter is_canonical } } }"""
for v in GNOMAD_VARIANTS:
    g = fetch("https://gnomad.broadinstitute.org/api", f"gnomad/{v}.json",
              data=json.dumps({"query": Q, "variables": {"v": v}}).encode(),
              headers={"Content-Type": "application/json"})
    if g.get("errors") or not g.get("data", {}).get("variant"):
        (DL / f"gnomad/{v}.json").unlink()
        raise RuntimeError(f"gnomAD query failed for {v}: {g.get('errors')}")

# ---------------------------------------------------------------- FinnGen R12 platelet count, TADA1 span (remote tabix)
fg = DL / "finngen" / "finngen_R12_3007461_TADA1.tsv"
if not (fg.exists() and fg.stat().st_size > 0):
    fg.parent.mkdir(parents=True, exist_ok=True)
    # tabix writes the downloaded index into the working directory, so run it inside the download folder
    out = subprocess.run([TABIX, "-h", FG, f"{CHROM}:{START}-{END}"], cwd=fg.parent, check=True,
                         capture_output=True, text=True).stdout
    if out.count("\n") < 10:
        raise RuntimeError("FinnGen tabix query returned fewer than 10 lines")
    fg.write_text(out)
    print(f"got  {fg}", flush=True)

# ---------------------------------------------------------------- IMPC statistical results for Tada1
fl = ("marker_symbol,parameter_name,parameter_stable_id,procedure_name,zygosity,p_value,"
      "genotype_effect_parameter_estimate,female_mutant_count,male_mutant_count,female_control_count,"
      "male_control_count,phenotyping_center,status,statistical_method,data_type")
fetch("https://www.ebi.ac.uk/mi/impc/solr/statistical-result/select?"
      + urllib.parse.urlencode({"q": 'marker_symbol:Tada1 AND procedure_name:"Hematology"', "rows": 1000,
                                "wt": "json", "fl": fl, "sort": "parameter_stable_id asc,zygosity asc"}),
      "impc/statistical_result_Tada1_hematology.json")

# ---------------------------------------------------------------- All of Us All by All (gene burden, public browser)
AOU = "https://allbyall.researchallofus.org/api"
a = fetch(f"{AOU}/genes/phewas/{GENE}?gene_contract=burden_direction_v1", f"aou/gene_phewas_{GENE}.json")
if not a.get("data"):
    raise RuntimeError("All by All gene PheWAS returned no rows")
for aid in AOU_ANALYSES:
    fetch(f"{AOU}/analyses/{aid}", f"aou/analysis_{aid}.json")

# ---------------------------------------------------------------- Ensembl transcript record
fetch(f"https://rest.ensembl.org/lookup/id/{TRANSCRIPT}?expand=1", f"ensembl/{TRANSCRIPT}.json",
      headers={"Content-Type": "application/json"})
print("00_fetch.py: done", flush=True)
