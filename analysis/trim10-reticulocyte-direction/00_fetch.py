#!/usr/bin/env python3
"""Fetch and cache the public inputs of trim10-reticulocyte-direction (called by fetch_data.sh).

Writes raw responses to DATA/trim10-reticulocyte-direction/dl/. Existing non-empty files are kept, so a second run
downloads nothing. Network errors propagate after retries (no silent fallbacks).

  Europe PMC: full-text JATS XML of Chen et al. 2025, Science Progress (PMC12696314), whose Table 2 is checked.
  AstraZeneca PheWAS Portal API (azphewas.com): every gene-level (collapsing) model's continuous-trait results for
    TRIM10 in the UK Biobank dataset that reproduces the paper's Table 2 (dataset id below), and the model list.
  Genebass browser API (main.genebass.org; UK Biobank 394,841 exomes): the pLoF gene-burden PheWAS of TRIM10, its
    variant QC/annotation, and its single-variant results for mean reticulocyte volume (field 30260), reticulocyte
    count (30250), reticulocyte percentage (30240) and mean corpuscular volume (30040).
  IMPC statistical results (www.ebi.ac.uk/mi/impc/solr): hematology results for the Trim10 knockout line.
  Ensembl REST: TRIM10 gene record (GRCh38).
  FinnGen release 12 public lab-value GWAS: reticulocyte percentage (OMOP 3027945) and mean corpuscular volume
    (3024731), rows within 1 Mb of TRIM10, by remote tabix.
"""
import gzip
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "trim10-reticulocyte-direction" / "dl"
DL.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
ENS = "ENSG00000204613"
GB = "https://main.genebass.org/api"
AZ = "https://azphewas.com/api"
AZ_DATASET = "6319c068-fd59-46d8-85ee-82d82482eb14"   # UK Biobank gene-level results that match Chen 2025 Table 2
GB_TRAITS = ["30260", "30250", "30240", "30040"]
FG = {"3027945": "retic_pct", "3024731": "mcv"}
FLANK = 1_000_000


def get_bytes(url, headers=None, tries=6):
    h = dict(UA, **(headers or {}))
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=600) as r:
                body = r.read()
            return gzip.decompress(body) if body[:2] == b"\x1f\x8b" else body
        except urllib.error.HTTPError as e:
            if e.code == 404 or k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: HTTP {e.code}", file=sys.stderr, flush=True)
        except Exception as e:  # retry transient network errors, then re-raise
            if k == tries - 1:
                raise
            print(f"   retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
        time.sleep(10 * 2 ** k)


def fetch_json(url, name):
    fp = DL / name
    if fp.exists() and fp.stat().st_size > 0:
        return json.loads(fp.read_text())
    body = get_bytes(url)
    parsed = json.loads(body)
    fp.write_bytes(body)
    print(f"got  {fp}", flush=True)
    time.sleep(1)
    return parsed


# ------------------------------------------------------------------ Chen et al. 2025 full text (Europe PMC)
fp = DL / "chen2025_PMC12696314.xml"
if not (fp.exists() and fp.stat().st_size > 0):
    body = get_bytes("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12696314/fullTextXML")
    if b"<article" not in body:
        raise RuntimeError("Europe PMC did not return the article XML")
    fp.write_bytes(body)
    print(f"got  {fp}", flush=True)

# ------------------------------------------------------------------ AstraZeneca PheWAS Portal, TRIM10 gene-level
fp = DL / "az_TRIM10_continuous.json"
if not (fp.exists() and fp.stat().st_size > 0):
    models = fetch_json(f"{AZ}/datasets/v1/{AZ_DATASET}/collapsing_models", "az_collapsing_models.json")["data"]
    out = {"gene": "TRIM10", "dataset": AZ_DATASET, "traits_type": "continuous", "models": [], "rows": [],
           "missing_models": []}
    for m in [m for m in models if m["kind"] == "gene_level"]:
        out["models"].append(m)
        u = (f"{AZ}/glr/v1/{AZ_DATASET}/gene/TRIM10/associations/continuous?"
             f"collapsing_model_ids={m['id']}")
        try:
            d = json.loads(get_bytes(u))
        except urllib.error.HTTPError as e:
            if e.code == 404:   # the portal returns 404 when a model has no results for the gene
                print(f"   no results for model {m['name']}", file=sys.stderr, flush=True)
                out["missing_models"].append(m["name"])
                continue
            raise
        for rows in d["data"]["associations"].values():
            for r in rows:
                r["model"] = m["name"]
                out["rows"].append(r)
        time.sleep(1.5)
    if not out["rows"]:
        raise RuntimeError("AstraZeneca PheWAS Portal returned no TRIM10 rows")
    fp.write_text(json.dumps(out))
    print(f"got  {fp} ({len(out['rows'])} rows)", flush=True)

# ------------------------------------------------------------------ Genebass
fetch_json(f"{GB}/phewas/{ENS}?burdenSet=pLoF", "gb_phewas_TRIM10_pLoF.json")
fetch_json(f"{GB}/gene/{ENS}/variant-qc", "gb_vqc_TRIM10.json")
for t in GB_TRAITS:
    an = f"continuous-{t}-both_sexes--irnt"
    va = fetch_json(f"{GB}/gene/{ENS}/variant-associations/{an}", f"gb_va_TRIM10_{an}.json")
    if not va:
        raise RuntimeError(f"Genebass returned no variant associations for TRIM10 {an}")

# ------------------------------------------------------------------ IMPC hematology, Trim10 knockout
q = {"q": "marker_symbol:Trim10 AND procedure_name:Hematology", "rows": "200", "wt": "json",
     "fl": ("parameter_name,zygosity,sex,genotype_effect_parameter_estimate,p_value,genotype_effect_p_value,"
            "female_ko_effect_p_value,male_ko_effect_p_value,female_ko_parameter_estimate,male_ko_parameter_estimate,"
            "phenotyping_center,allele_symbol,status,male_mutant_count,female_mutant_count,male_control_count,"
            "female_control_count")}
impc = fetch_json("https://www.ebi.ac.uk/mi/impc/solr/statistical-result/select?" + urllib.parse.urlencode(q),
                  "impc_trim10_hematology.json")
if not impc["response"]["docs"]:
    raise RuntimeError("IMPC returned no Trim10 hematology results")

# ------------------------------------------------------------------ Ensembl gene record and FinnGen region rows
gi = fetch_json(f"https://rest.ensembl.org/lookup/id/{ENS}?content-type=application/json", "ens_lookup_TRIM10.json")
chrom, start, end = str(gi["seq_region_name"]), int(gi["start"]), int(gi["end"])
for ph, name in FG.items():
    fp = DL / f"finngen_R12_{ph}_TRIM10_1Mb.tsv"
    if fp.exists() and fp.stat().st_size > 0:
        continue
    import pysam
    url = f"https://storage.googleapis.com/finngen-public-data-r12/lab_values/summary_stats/finngen_R12_{ph}.gz"
    tbi_dir = DL / "tbi"
    tbi_dir.mkdir(exist_ok=True)
    cwd = os.getcwd()
    os.chdir(tbi_dir)  # pysam caches the remote index in the working directory
    try:
        tb = pysam.TabixFile(url)
        recs = list(tb.fetch(chrom, start - FLANK - 1, end + FLANK))
    finally:
        os.chdir(cwd)
    if not recs:
        raise RuntimeError(f"no FinnGen rows for {ph}")
    cols = ["chrom", "pos", "ref", "alt", "pval", "mlogp", "beta", "sebeta", "af_alt"]
    with open(fp, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in recs:
            f.write("\t".join(r.split("\t")[:9]) + "\n")
    print(f"got  {fp} ({len(recs)} rows)", flush=True)
print("00_fetch.py: done")
