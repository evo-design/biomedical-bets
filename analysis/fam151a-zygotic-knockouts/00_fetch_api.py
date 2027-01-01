"""Pull the web-API inputs of fam151a-zygotic-knockouts into DL (cached: existing files are kept).

    python3 -I analysis/fam151a-zygotic-knockouts/00_fetch_api.py <DL>

  - gnomAD v4.1 GraphQL API: every FAM151A variant with its annotation (LOFTEE call and flags, transcript, HGVS),
    and exome and genome allele counts, homozygote counts, and filters, overall and by genetic ancestry group.
  - InterPro API: Pfam domains of FAM151A (UniProt Q8WW52), and the UniProt record (length).
Each call is retried with back-off; a call that still fails stops the pipeline.
"""
import gzip
import json
import sys
import time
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
            print("got ", url, "->", dest)
            return obj
        except Exception as e:  # noqa: BLE001 - logged and retried, then re-raised
            last = e
            print(f"WARNING attempt {a + 1}/{tries} failed for {url}: {e}", file=sys.stderr, flush=True)
            time.sleep(min(120, 10 * (a + 1)))
    raise RuntimeError(f"giving up on {url}: {last}")


Q = """query($sym: String!) { gene(gene_symbol: $sym, reference_genome: GRCh38) { gene_id symbol canonical_transcript_id
  mane_select_transcript { ensembl_id ensembl_version refseq_id }
  variants(dataset: gnomad_r4) { variant_id pos consequence lof lof_filter lof_flags transcript_id hgvsc hgvsp flags
    exome { ac an homozygote_count filters populations { id ac an homozygote_count } }
    genome { ac an homozygote_count filters populations { id ac an homozygote_count } } } } }"""
d = fetch("https://gnomad.broadinstitute.org/api", "gnomad/FAM151A_gnomad_r4.json", data={"query": Q, "variables": {"sym": "FAM151A"}})
if not d["data"]["gene"]["variants"]:
    raise SystemExit("ERROR: gnomAD returned no FAM151A variants")
fetch("https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/Q8WW52/", "interpro/Q8WW52_pfam.json")
fetch("https://rest.uniprot.org/uniprotkb/Q8WW52.json", "uniprot/Q8WW52.json")
print("00_fetch_api.py done")
