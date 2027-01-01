"""Download the sequence inputs (called by fetch_data.sh). Files that already exist are kept.

- Genome regions (regions.tsv: assembly sequence accession, start, end; 1-based, inclusive) from NCBI E-utilities,
  one FASTA per region in DATA/wild-mammal-knockouts/nlrp3_molossids/regions/<label>_<gene>.fna, and the NCBI titles of the
  sequences that carry them (contigs.tsv: which chromosome each locus sits on).
- Query proteins (queries.tsv) from UniProt (canonical sequence) or NCBI protein, in DATA/.../queries/<label>.faa.

The region coordinates follow from the whole-assembly protein search in 00a_locate_loci.py (run once; its hits are
in locus_hits.tsv): the NLRP3 region spans the best human NLRP3 and ZNF496 hits (the two genes are neighbors in
mammals) with 20 kb of flank, and the NLRP12 region the best human NLRP12 hit with 20 kb of flank. Only these regions
are needed to reproduce the rest of the analysis.

- NCBI Gene record counts for a few symbol and taxon queries (gene_queries.tsv), saved once, with the retrieval date,
  in ncbi_gene_counts.tsv in this folder, so that later runs use the same values. Delete that file to query again.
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

D = DATA / "wild-mammal-knockouts" / "nlrp3_molossids"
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


def write(path, header, seq):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    with open(tmp, "w") as f:
        f.write(f">{header}\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i:i + 80] + "\n")
    tmp.rename(path)
    print("wrote", path, len(seq))


rows = list(csv.DictReader(open(HERE / "regions.tsv"), delimiter="\t"))

# genome regions
for r in rows:
    out = D / "regions" / f"{r['label']}_{r['gene']}.fna"
    if out.exists() and out.stat().st_size:
        continue
    s, e = int(r["start"]), int(r["end"])
    seq = fasta_seq(get(f"{EU}/efetch.fcgi", params={"db": "nuccore", "id": r["seq_accession"], "rettype": "fasta",
                                                     "retmode": "text", "seq_start": s, "seq_stop": e}).text)
    time.sleep(0.5)
    if len(seq) != e - s + 1:
        raise RuntimeError(f"{r['seq_accession']}:{s}-{e} returned {len(seq)} bases")
    write(out, f"{r['seq_accession']}:{s}-{e}", seq)

# titles of the sequences that carry the loci
out = D / "regions" / "contigs.tsv"
if not (out.exists() and out.stat().st_size):
    accs = sorted({r["seq_accession"] for r in rows})
    res = get(f"{EU}/esummary.fcgi", params={"db": "nuccore", "id": ",".join(accs), "retmode": "json"}).json()["result"]
    with open(out.with_suffix(".part"), "w") as f:
        f.write("seq_accession\ttitle\tlength\n")
        for u in res["uids"]:
            f.write(f"{res[u]['accessionversion']}\t{res[u]['title']}\t{res[u]['slen']}\n")
    out.with_suffix(".part").rename(out)
    print("wrote", out)

# NCBI Gene record counts (saved once; the live database changes over time)
out = HERE / "ncbi_gene_counts.tsv"
if not (out.exists() and out.stat().st_size):
    with open(out.with_suffix(".part"), "w") as f:
        f.write("label\tterm\tcount\tretrieved\n")
        for line in open(HERE / "gene_queries.tsv"):
            if line.startswith("#") or not line.strip():
                continue
            label, term = line.rstrip("\n").split("\t")
            res = get(f"{EU}/esearch.fcgi", params={"db": "gene", "term": term, "retmode": "json"}).json()
            f.write(f"{label}\t{term}\t{res['esearchresult']['count']}\t{time.strftime('%Y-%m-%d')}\n")
            time.sleep(0.5)
    out.with_suffix(".part").rename(out)
    print("wrote", out)

# query proteins
for line in open(HERE / "queries.tsv"):
    if line.startswith("#") or not line.strip():
        continue
    label, source, acc, gene, note = line.rstrip("\n").split("\t")
    out = D / "queries" / f"{label}.faa"
    if out.exists() and out.stat().st_size:
        continue
    if source == "uniprot":
        txt = get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta").text
    else:
        txt = get(f"{EU}/efetch.fcgi", params={"db": "protein", "id": acc, "rettype": "fasta", "retmode": "text"}).text
        time.sleep(0.5)
    write(out, label, fasta_seq(txt))
