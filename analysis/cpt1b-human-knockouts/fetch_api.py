"""Download the public API answers used by analysis/cpt1b-human-knockouts (called by fetch_data.sh).

Usage: python3 -I fetch_api.py DL_DIR
Every answer is saved as JSON under DL_DIR; an existing non-empty file is kept. Network errors are retried with
backoff and then raised. GraphQL answers that contain "errors" stop the script.
"""
import gzip
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

DL = Path(sys.argv[1])
DL.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "biomedical-bets-fetch/1.0"}
GNOMAD = "https://gnomad.broadinstitute.org/api"
MANE = "ENST00000312108"                 # CPT1B MANE Select transcript
VARIANTS = {"splice": "22-50574334-C-T",  # c.970+1G>A (GRCh38)
            "stop": "22-50574555-C-A"}    # c.823G>T, p.Gly275Ter (GRCh38)
V2_RSIDS = {"splice": "rs776580440", "stop": "rs1423058127"}   # the same two variants in gnomAD v2.1 (GRCh37)

Q_GENE = """query($s:String!){ gene(gene_symbol:$s, reference_genome:GRCh38){ gene_id symbol chrom start stop
  canonical_transcript_id mane_select_transcript{ ensembl_id ensembl_version refseq_id }
  gnomad_constraint { exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper pli }
  pext { flags regions { start stop mean tissues { tissue value } } }
  variants(dataset:gnomad_r4){ variant_id pos ref alt rsids consequence hgvsc hgvsp lof lof_filter lof_flags
     transcript_id flags exome { ac an homozygote_count filters } genome { ac an homozygote_count filters } } } }"""
Q_TX = """query($t:String!){ transcript(transcript_id:$t, reference_genome:GRCh38){ transcript_id transcript_version
  chrom start stop strand exons { feature_type start stop } gene { symbol } } }"""
Q_VARIANT = """query($vid:String!){ variant(variantId:$vid, dataset:gnomad_r4){ variant_id pos ref alt rsids flags
  lof_curations { gene_id gene_symbol verdict flags project }
  in_silico_predictors { id value flags }
  transcript_consequences { gene_symbol gene_id transcript_id transcript_version major_consequence hgvsc hgvsp
                            is_canonical is_mane_select lof lof_filter lof_flags }
  exome { ac an homozygote_count filters flags quality_metrics { allele_balance { alt { bin_edges bin_freq } } } }
  genome { ac an homozygote_count filters flags } } }"""
Q_V2 = """query($rs:String!){ variant(rsid:$rs, dataset:gnomad_r2_1){ variant_id pos rsids flags
  lof_curations { gene_symbol verdict flags project }
  exome { ac an homozygote_count filters } genome { ac an homozygote_count filters } } }"""


def fetch(url, dest, data=None, headers=None):
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return
    h = dict(UA, **(headers or {}))
    last = None
    for k in range(6):
        try:
            req = urllib.request.Request(url, data=data, headers=h)
            with urllib.request.urlopen(req, timeout=300) as r:
                raw = r.read()
            break
        except urllib.error.HTTPError as e:   # a client error (4xx other than 429) is a bad request: fail now
            if 400 <= e.code < 500 and e.code != 429:
                raise RuntimeError(f"{url}: HTTP {e.code} {e.read()[:300]!r}") from e
            last = e
            print(f"retry {k} {url}: {e!r}", flush=True)
            time.sleep(10 * 2 ** k)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:   # network: retry with backoff
            last = e
            print(f"retry {k} {url}: {e!r}", flush=True)
            time.sleep(10 * 2 ** k)
    else:
        raise RuntimeError(f"failed {url}: {last!r}")
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    d = json.loads(raw)
    if isinstance(d, dict) and d.get("errors"):
        raise RuntimeError(f"API errors for {dest.name}: {json.dumps(d['errors'])[:500]}")
    dest.write_text(json.dumps(d))
    print("got ", dest)


def graphql(query, variables, dest):
    body = json.dumps({"query": query, "variables": variables}).encode()
    fetch(GNOMAD, dest, data=body, headers={"Content-Type": "application/json"})
    time.sleep(1)


graphql(Q_GENE, {"s": "CPT1B"}, DL / "gnomad_r4_cpt1b_gene.json")
graphql(Q_TX, {"t": MANE}, DL / "gnomad_mane_transcript.json")
for k, vid in VARIANTS.items():
    graphql(Q_VARIANT, {"vid": vid}, DL / f"gnomad_r4_variant_{k}.json")
for k, rs in V2_RSIDS.items():
    graphql(Q_V2, {"rs": rs}, DL / f"gnomad_r2_variant_{k}.json")
fetch("https://main.genebass.org/api/phewas/ENSG00000205560?burdenSet=pLoF", DL / "genebass_cpt1b_plof.json")
fetch("https://www.ebi.ac.uk/mi/impc/solr/experiment/select?q=gene_symbol:Cpt1b&rows=0&wt=json",
      DL / "impc_cpt1b_experiments.json")
