"""Download the sequence inputs (called by fetch_data.sh). Files that already exist are kept.

- Genome regions (regions.tsv: assembly sequence accession, start, end; 1-based, inclusive) from NCBI E-utilities,
  one FASTA per region in DATA/wild-mammal-knockouts/apoc3_camelids/regions/<label>.fna, and the NCBI titles of the sequences that
  carry them (regions/contigs.tsv).
- Query proteins (queries.tsv) from UniProt (canonical sequence), in DATA/wild-mammal-knockouts/apoc3_camelids/queries/<label>.faa.
- NCBI RefSeq protein records (GenPept text) of the four camelid APOC3 models (refseq_models.tsv), in
  DATA/wild-mammal-knockouts/apoc3_camelids/refseq/<accession>.gp.

The regions hold the apolipoprotein cluster (APOA1, APOC3, APOA4, APOA5). They were found by aligning human APOA1 to
each whole assembly with miniprot and keeping the best hit with 30 kb of flank on each side; only these regions are
needed to reproduce the analysis.
"""
import csv
import json
import sys
import time
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "apoc3_camelids"
UA = {"User-Agent": "generic-research-client/1.0 (python-requests)"}
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def get(url, **kw):
    for i in range(6):
        r = requests.get(url, headers=UA, timeout=300, **kw)
        if r.status_code == 429 or r.status_code >= 500:
            print("WARN", r.status_code, url, "retrying", file=sys.stderr)
            time.sleep(10 * (i + 1))
            continue
        r.raise_for_status()
        return r
    r.raise_for_status()


def fasta_seq(text):
    return "".join(x.strip() for x in text.splitlines() if not x.startswith(">")).upper()


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(text)
    tmp.rename(path)
    print("wrote", path)


def write_fasta(path, header, seq):
    write_text(path, f">{header}\n" + "".join(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80)))


def have(path):
    return path.exists() and path.stat().st_size > 0


rows = list(csv.DictReader(open(HERE / "regions.tsv"), delimiter="\t"))

# genome regions
for r in rows:
    out = D / "regions" / f"{r['label']}.fna"
    if have(out):
        continue
    s, e = int(r["start"]), int(r["end"])
    seq = fasta_seq(get(f"{EU}/efetch.fcgi", params={"db": "nuccore", "id": r["seq_accession"], "rettype": "fasta",
                                                     "retmode": "text", "seq_start": s, "seq_stop": e}).text)
    time.sleep(0.5)
    if len(seq) != e - s + 1:
        raise RuntimeError(f"{r['seq_accession']}:{s}-{e} returned {len(seq)} bases")
    write_fasta(out, f"{r['seq_accession']}:{s}-{e}", seq)

# titles of the sequences that carry the regions
out = D / "regions" / "contigs.tsv"
if not have(out):
    accs = sorted({r["seq_accession"] for r in rows})
    res = get(f"{EU}/esummary.fcgi", params={"db": "nuccore", "id": ",".join(accs), "retmode": "json"}).json()["result"]
    lines = sorted(f"{res[u]['accessionversion']}\t{res[u]['title']}\t{res[u]['slen']}" for u in res["uids"])
    write_text(out, "seq_accession\ttitle\tlength\n" + "".join(x + "\n" for x in lines))

# query proteins
for q in csv.DictReader(open(HERE / "queries.tsv"), delimiter="\t"):
    out = D / "queries" / f"{q['label']}.faa"
    if have(out):
        continue
    if q["source"] != "uniprot":
        raise SystemExit(f"unknown source {q['source']}")
    seq = fasta_seq(get(f"https://rest.uniprot.org/uniprotkb/{q['accession']}.fasta").text)
    write_fasta(out, f"{q['label']} {q['accession']}", seq)

# RefSeq camelid models (GenPept)
for m in csv.DictReader(open(HERE / "refseq_models.tsv"), delimiter="\t"):
    out = D / "refseq" / f"{m['accession']}.gp"
    if have(out):
        continue
    txt = get(f"{EU}/efetch.fcgi", params={"db": "protein", "id": m["accession"], "rettype": "gp",
                                           "retmode": "text"}).text
    time.sleep(0.5)
    if "LOCUS" not in txt:
        raise RuntimeError(f"no GenPept record for {m['accession']}")
    write_text(out, txt)
print("00_fetch_inputs.py: done")
