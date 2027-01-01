"""Write the miniprot query FASTA (UniProt canonical sequences, renamed to the query names in queries.tsv)."""
from common import DL, D, queries

out = D / "queries.faa"
with open(out, "w") as fo:
    for q in queries():
        lines = (DL / "uniprot" / f"{q['uniprot']}.fasta").read_text().strip().splitlines()
        if not lines or not lines[0].startswith(">"):
            raise RuntimeError(f"bad FASTA for {q['uniprot']}")
        seq = "".join(lines[1:])
        fo.write(f">{q['query']}\n{seq}\n")
print("queries:", len(queries()), "->", out)
