"""Download the public API answers used by analysis/fbxw8-human-knockouts (called by fetch_data.sh).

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
VID = "12-117010390-CGT-C"          # FBXW8 c.1312_1313del, p.Val438GlnfsTer28 (GRCh38)

Q_VARIANT = """query($vid:String!){ variant(variantId:$vid, dataset:gnomad_r4){
  variant_id rsids pos ref alt flags
  exome { ac an homozygote_count filters populations { id ac an homozygote_count } }
  genome { ac an homozygote_count filters populations { id ac an homozygote_count } }
  joint { ac an homozygote_count filters }
  transcript_consequences { gene_symbol transcript_id is_mane_select hgvsc hgvsp lof lof_filter lof_flags
                            major_consequence }
}}"""
Q_GENE = """query($s:String!){ gene(gene_symbol:$s, reference_genome:GRCh38){ gene_id symbol
  gnomad_constraint { exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper pli }
  variants(dataset:gnomad_r4){ variant_id consequence hgvsp lof lof_filter lof_flags flags transcript_id
     exome { ac an homozygote_count filters } genome { ac an homozygote_count filters } } } }"""


def fetch(url, dest, data=None, headers=None, gz=False):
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
    if gz or raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    d = json.loads(raw)
    if isinstance(d, dict) and d.get("errors"):
        raise RuntimeError(f"API errors for {dest.name}: {json.dumps(d['errors'])[:500]}")
    dest.write_text(json.dumps(d))
    print("got ", dest)


def graphql(query, variables, dest):
    body = json.dumps({"query": query, "variables": variables}).encode()
    fetch(GNOMAD, dest, data=body, headers={"Content-Type": "application/json"})


graphql(Q_VARIANT, {"vid": VID}, DL / "gnomad_r4_variant.json")
graphql(Q_GENE, {"s": "FBXW8"}, DL / "gnomad_r4_fbxw8_gene.json")
fetch(f"https://public.api.researchallofus.org/v1/genomics/variant-details/{VID}", DL / "allofus_variant.json")
fetch("https://r12.finngen.fi/api/variant/12:117010390-CGT-C", DL / "finngen_r12_variant.json")
fetch("https://main.genebass.org/api/phewas/ENSG00000174989?burdenSet=pLoF", DL / "genebass_fbxw8_plof.json")
fetch("https://www.ebi.ac.uk/mi/impc/solr/experiment/select?q=gene_symbol:Fbxw8%20AND%20procedure_group:IMPC_VIA*"
      "&rows=200&wt=json", DL / "impc_fbxw8_viability.json")
fetch("https://rest.ensembl.org/lookup/id/ENSG00000174989?expand=1;content-type=application/json",
      DL / "ensembl_fbxw8_lookup.json")
