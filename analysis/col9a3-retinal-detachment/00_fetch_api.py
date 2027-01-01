"""Pull the Genebass inputs of col9a3-retinal-detachment into DL (cached: existing files are kept).

    python3 -I analysis/col9a3-retinal-detachment/00_fetch_api.py <DL>

Genebass (UK Biobank exomes, 394,841 people; https://genebass.org) API: the phenotype list; for COL9A3 the phenome-wide
pLoF burden results and the gene-level quality-control record; and, for COL9A3 and its paralog COL9A1, the gene
analysis (burden P values and the variant list of each mask) and the per-variant allele frequencies in cases and
controls for ICD-10 H33 (retinal detachments and breaks, first occurrence). Ensembl REST (GRCh38): the Variant Effect
Predictor annotation of the Finnish stop-gained allele (chr20:62838758 C>T) and the exon structure of the canonical
COL9A3 transcript it reports. Both servers can return intermittent errors, so each call is retried with back-off; a call
that still fails stops the pipeline.
"""
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

DL = Path(sys.argv[1])
UA = {"User-Agent": "Mozilla/5.0 (biomedical-bets analysis)"}
GB = "https://main.genebass.org/api"
ENS = "https://rest.ensembl.org"
COL9A3, COL9A1 = "ENSG00000092758", "ENSG00000112280"
H33 = "icd_first_occurrence-131178-both_sexes--"


def fetch(path, dest, tries=8, base=GB):
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        print("have", dest)
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    last = None
    for a in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(f"{base}/{path}", headers={**UA, "Content-Type": "application/json"}), timeout=300) as r:
                data = r.read()
            if data[:2] == b"\x1f\x8b":
                data = gzip.decompress(data)
            json.loads(data)
            dest.write_bytes(data)
            print("got ", path, "->", dest)
            return
        except Exception as e:  # noqa: BLE001 - logged and retried, then re-raised
            last = e
            print(f"WARNING attempt {a + 1}/{tries} failed for {path}: {e}", file=sys.stderr, flush=True)
            time.sleep(min(120, 10 * (a + 1)))
    raise RuntimeError(f"giving up on {path}: {last}")


fetch("phenotypes", "genebass/phenotypes.json")
fetch(f"phewas/{COL9A3}?burdenSet=pLoF", "genebass/col9a3_phewas_pLoF.json")
fetch(f"gene/{COL9A3}/gene-analysis-qc", "genebass/col9a3_gene_analysis_qc.json")
for g in (COL9A3, COL9A1):
    fetch(f"gene/{g}/analysis/{H33}", f"genebass/gene_{g}_analysis_{H33}.json")
    fetch(f"gene/{g}/variant-associations/{H33}", f"genebass/gene_{g}_variant-associations_{H33}.json")

fetch("vep/human/region/20:62838758-62838758:1/T?canonical=1&numbers=1&hgvs=1&mane=1",
      "ensembl/vep_chr20_62838758_C_T.json", base=ENS)
vep = json.loads((DL / "ensembl/vep_chr20_62838758_C_T.json").read_text())
tx = [t for t in vep[0]["transcript_consequences"]
      if t.get("gene_symbol") == "COL9A3" and t.get("canonical") and "stop_gained" in t["consequence_terms"]]
if len(tx) != 1:
    raise SystemExit(f"ERROR: expected one canonical COL9A3 stop_gained consequence, found {len(tx)}")
fetch(f"lookup/id/{tx[0]['transcript_id']}?expand=1", "ensembl/col9a3_canonical_transcript.json", base=ENS)
print("00_fetch_api.py done")
