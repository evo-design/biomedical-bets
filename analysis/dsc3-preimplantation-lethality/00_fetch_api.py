"""Pull the web-API inputs of dsc3-preimplantation-lethality into DL (cached: existing files are kept).

    python3 -I analysis/dsc3-preimplantation-lethality/00_fetch_api.py <DL>

  - IMPC Solr experiment core: every viability observation for Dsc3 (primary viability screen and the embryonic
    viability screens at E12.5, E14.5-E15.5, and E18.5).
  - IMPC Solr genotype-phenotype core: IMPC's significant phenotype calls for Dsc3.
  - gnomAD v4.1 GraphQL API: every DSC3 variant with its annotation (LOFTEE call and flags, transcript, HGVS) and
    exome and genome counts, and the exon structure of the MANE Select transcript.
  - UniProt Q14574 (DSC3): length and features (signal peptide, propeptide, cadherin domains, transmembrane helix).
Each call is retried with back-off; a call that still fails stops the pipeline.
"""
import gzip
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

DL = Path(sys.argv[1])
UA = {"User-Agent": "Mozilla/5.0 (biomedical-bets analysis)"}


def fetch(url, dest, data=None, tries=8):
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for a in range(tries):
        try:
            req = urllib.request.Request(url, headers={**UA, "Content-Type": "application/json", "Accept-Encoding": "gzip"},
                                         data=None if data is None else json.dumps(data).encode())
            with urllib.request.urlopen(req, timeout=300) as r:
                raw = r.read()
            while raw[:2] == b"\x1f\x8b":
                raw = gzip.decompress(raw)
            obj = json.loads(raw)
            if isinstance(obj, dict) and obj.get("errors"):
                raise RuntimeError(f"API errors: {str(obj['errors'])[:300]}")
            dest.write_bytes(raw)
            print("got ", url[:120], "->", dest)
            return obj
        except Exception as e:  # noqa: BLE001 - logged and retried, then re-raised
            last = e
            print(f"WARNING attempt {a + 1}/{tries} failed for {url[:120]}: {e}", file=sys.stderr, flush=True)
            time.sleep(min(120, 10 * (a + 1)))
    raise RuntimeError(f"giving up on {url}: {last}")


SOLR = "https://www.ebi.ac.uk/mi/impc/solr"
q = ("gene_symbol:Dsc3 AND (procedure_stable_id:IMPC_VIA* OR procedure_stable_id:IMPC_EVL* OR "
     "procedure_stable_id:IMPC_EVM* OR procedure_stable_id:IMPC_EVO* OR procedure_stable_id:IMPC_EVP*)")
d = fetch(f"{SOLR}/experiment/select?" + urllib.parse.urlencode({"q": q, "rows": 200, "wt": "json"}), "impc/via_dsc3.json")
if not d["response"]["docs"]:
    raise SystemExit("ERROR: IMPC returned no Dsc3 viability rows")
fetch(f"{SOLR}/genotype-phenotype/select?" + urllib.parse.urlencode({"q": "marker_symbol:Dsc3", "rows": 100, "wt": "json"}),
      "impc/gp_dsc3.json")

Q = """query($sym: String!) { gene(gene_symbol: $sym, reference_genome: GRCh38) { gene_id symbol
  mane_select_transcript { ensembl_id ensembl_version refseq_id }
  variants(dataset: gnomad_r4) { variant_id pos consequence lof lof_filter lof_flags transcript_id hgvsc hgvsp flags
    exome { ac an homozygote_count filters } genome { ac an homozygote_count filters } } } }"""
g = fetch("https://gnomad.broadinstitute.org/api", "gnomad/DSC3_gnomad_r4.json", data={"query": Q, "variables": {"sym": "DSC3"}})
if not g["data"]["gene"]["variants"]:
    raise SystemExit("ERROR: gnomAD returned no DSC3 variants")
mane = g["data"]["gene"]["mane_select_transcript"]["ensembl_id"]
QT = """query($id: String!) { transcript(transcript_id: $id, reference_genome: GRCh38) { transcript_id strand
  exons { feature_type start stop } } }"""
time.sleep(5)
fetch("https://gnomad.broadinstitute.org/api", f"gnomad/DSC3_{mane}_exons.json", data={"query": QT, "variables": {"id": mane}})
fetch("https://rest.uniprot.org/uniprotkb/Q14574.json", "uniprot/Q14574.json")
print("00_fetch_api.py done")
