"""Write the query FASTA files: all queries (BLASTP, Pfam), and the miniprot set (opossum and Xenopus proteins with
the human GAD2 and APBB1IP proteins that anchor the syntenic interval)."""
from common import D, DL, table, read_fasta

qs = table("queries.tsv")
D.mkdir(parents=True, exist_ok=True)
seqs = {}
for q in qs:
    s = read_fasta(DL / "queries" / f"{q['accession']}.fasta")
    if len(s) != 1:
        raise RuntimeError(f"{q['accession']}: expected one sequence, found {len(s)}")
    seqs[q["query"]] = next(iter(s.values()))
with open(D / "queries.faa", "w") as f:
    for q in qs:
        f.write(f">{q['query']}\n{seqs[q['query']]}\n")
with open(D / "miniprot_queries.faa", "w") as f:
    for k in ["opossum", "xenopus", "human_GAD2", "human_APBB1IP"]:
        f.write(f">{k}\n{seqs[k]}\n")
with open(D / "opossum.faa", "w") as f:
    f.write(f">opossum\n{seqs['opossum']}\n")
print({k: len(v) for k, v in seqs.items()})
