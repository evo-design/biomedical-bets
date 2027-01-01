"""Download the public API records used by analysis/myl7-heart-rate (no login needed for any of them).

Called by fetch_data.sh. Each record is saved once as raw JSON under DATA/myl7-heart-rate/api/; existing files are
kept, so a re-run uses the copies the analysis was built on (accessed 25 December 2026). HTTP errors are raised.

    python3 analysis/myl7-heart-rate/00_fetch_api.py [OUTDIR]
"""
import gzip
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else DATA / "myl7-heart-rate" / "api"
GENE = "ENSG00000106631"                                   # MYL7
AOU = "https://allbyall.researchallofus.org/api"
GENEBASS = "https://main.genebass.org/api"
AZ = "https://azphewas.com/api"
AZ_470K = "ba08a93f-501e-44e6-a332-98ce2f852279"           # AstraZeneca PheWAS portal, UK Biobank 470k exomes (v5)
OT = "https://api.platform.opentargets.org/api/v4/graphql"
ENSEMBL = "https://rest.ensembl.org"


def fetch(url, body=None):
    hdr = {"Accept": "application/json", "User-Agent": "generic-research-client", "Accept-Encoding": "identity"}
    if body is not None:
        hdr["Content-Type"] = "application/json"
    last = None
    for t in range(5):
        try:
            req = urllib.request.Request(url, data=body.encode() if body else None, headers=hdr)
            with urllib.request.urlopen(req, timeout=180) as r:
                raw = r.read()
            if raw[:2] == b"\x1f\x8b":     # Genebass returns gzip whatever the request says
                raw = gzip.decompress(raw)
            txt = raw.decode()
            json.loads(txt)                # must be valid JSON
            return txt
        except urllib.error.HTTPError as e:
            last = repr(e)
            if e.code in (400, 404):
                break
        except Exception as e:  # network errors are retried, then raised
            last = repr(e)
        print(f"WARN retry {t} {url}: {last[:200]}", flush=True)
        time.sleep(5 * 2 ** t)
    raise RuntimeError(f"failed {url}: {last}")


def get(name, url, body=None):
    dest = OUT / name
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest}")
        return
    txt = fetch(url, body)
    tmp = dest.with_suffix(".part")
    tmp.write_text(txt)
    tmp.rename(dest)
    print(f"get  {url} -> {dest}", flush=True)
    time.sleep(1)


def aou_variants(analysis, ancestry):
    return (f"{AOU}/variants/associations/gene/{GENE}?ancestry_group={ancestry}&analysis_id={urllib.parse.quote(analysis)}"
            "&sequencing_type=exome&query_mode=slow")


def ot_query(variant, extra_ids):
    ids = ",".join(f'\\"{v}\\"' for v in [variant] + extra_ids)
    q = ("query { variant(variantId: \\\"%s\\\") { id rsIds credibleSets(page:{index:0,size:100}) { count rows { "
         "studyLocusId studyId finemappingMethod variant { id } pValueMantissa pValueExponent beta study { traitFromSource } "
         "locus(variantIds:[%s]) { rows { posteriorProbability variant { id } } } } } } }") % (variant, ids)
    return '{"query":"%s"}' % q


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # All of Us "All by All" public browser: per-variant results for every MYL7 variant (exome callset)
    for anc in ["EUR", "AFR", "AMR", "meta"]:
        get(f"aou_heart-rate-mean_{anc}_exome.json", aou_variants("heart-rate-mean", anc))
    get("aou_3004501_EUR_MYL7.json", aou_variants("3004501", "EUR"))      # blood glucose
    get("aou_3004410_EUR_MYL7.json", aou_variants("3004410", "EUR"))      # HbA1c
    get("aou_analyses_eur.json", f"{AOU}/analyses?ancestry_group=EUR")    # sample sizes
    # rhythm diagnoses (phecodes and one survey item), European ancestry
    for code in ["CV_416.21", "836828", "CV_416.7", "CV_416.71", "CV_417.3", "CV_419.1", "CV_416.4", "CV_416.411"]:
        get(f"aou_{code}_EUR_MYL7.json", aou_variants(code, "EUR"))
    # Genebass (UK Biobank 394k exomes), pulse rate (field 102): gene masks, per-variant results, variant annotation
    an = "continuous-102-both_sexes--irnt"
    get("genebass_gene_analysis_102.json", f"{GENEBASS}/gene/{GENE}/analysis/{an}")
    get("genebass_gene_variants_102.json", f"{GENEBASS}/gene/{GENE}/variant-associations/{an}")
    get("genebass_gene_variantqc.json", f"{GENEBASS}/gene/{GENE}/variant-qc")
    # AstraZeneca PheWAS portal, 470k exomes: gene-level collapsing models and variant-level results for MYL7
    get("az_470k_v5_public_models.json", f"{AZ}/datasets/v1/{AZ_470K}/collapsing_models")
    models = json.loads((OUT / "az_470k_v5_public_models.json").read_text())["data"]
    for m in models:
        if m["kind"] != "gene_level" and m["name"] != "dominant":
            continue                       # of the variant-level models only the dominant one is used
        kind = "glr" if m["kind"] == "gene_level" else "vlr"
        get(f"az_470k_v5_public_{kind}_continuous_{m['name']}.json",
            f"{AZ}/{kind}/v1/{AZ_470K}/gene/MYL7/associations/continuous?collapsing_model_ids={m['id']}&max_pvalue=1")
    # qualifying variants of the flexnonsynmtr model for pulse rate (field 102), European ancestry
    flex = [m["id"] for m in models if m["name"] == "flexnonsynmtr"][0]
    get("az_470k_qv_102_flexnonsynmtr.json",
        f"{AZ}/variants/v1/{AZ_470K}/qualifying-variants/?gene_id=MYL7&phenotype_id=dd036e4f-7ca4-47ec-9bd3-7fd1d3f45ac9"
        f"&collapsing_model_id={flex}&traits_type=continuous&category_id=0c2b5af4-8d3b-45a7-a730-a1e2eaf90a60&ancestry=EUR")
    # Ensembl VEP (GRCh38) with AlphaMissense, CADD, REVEL, conservation and SpliceAI
    plug = "AlphaMissense=1&CADD=1&REVEL=1&Conservation=1&SpliceAI=1&canonical=1"
    get("vep_rs117678382.json", f"{ENSEMBL}/vep/human/id/rs117678382?{plug}&content-type=application/json")
    get("vep_N99S.json", f"{ENSEMBL}/vep/human/region/7:44140325-44140325:1/C?{plug}&content-type=application/json")
    # Open Targets Platform: fine-mapped credible sets containing G118S and the CAMK2B missense lead rs35452727
    get("ot_credsets_G118S.json", OT, ot_query("7_44139807_C_T", []))
    get("ot_credsets_CAMK2B_rs35452727.json", OT, ot_query("7_44226585_C_T", ["7_44139807_C_T"]))
    get("ot_meta.json", OT, '{"query":"query { meta { dataVersion { year month } } }"}')


if __name__ == "__main__":
    main()
