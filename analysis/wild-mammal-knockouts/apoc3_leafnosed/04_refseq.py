"""NCBI RefSeq APOC3 models of three leaf-nosed bats: title flags and the residue at the codon-19 site.

Reads DL/refseq/<accession>.fasta for XP_045693423.1 (Phyllostomus hastatus), XP_024426533.1 (Desmodus rotundus), and
XP_035885869.1 (Phyllostomus discolor) and writes results/refseq_apoc3.tsv: accession, species, whether the title says
"LOW QUALITY PROTEIN", the residue that follows the conserved Leu-Ala-Ser-Val/Ala of the signal peptide (the residue
encoded by the codon homologous to human Arg19), its position in the model, and the model length.
Also copies the human APOC3 query (UniProt P02656) to results/P02656.fasta, so that 05_numbers.py reads only results/.
"""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "apoc3_leafnosed" / "dl" / "refseq"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
ACCS = ["XP_045693423.1", "XP_024426533.1", "XP_035885869.1"]

rows = []
for acc in ACCS:
    lines = open(DL / f"{acc}.fasta").read().splitlines()
    head, seq = lines[0], "".join(lines[1:])
    m = re.search(r"\[(.+)\]", head)
    hit = re.search(r"LAS[VA]", seq[:30])
    if hit is None:
        raise SystemExit(f"{acc}: no LAS[VA] motif in the first 30 residues")
    pos = hit.end() + 1
    rows.append(dict(accession=acc, species=m.group(1), low_quality=int("LOW QUALITY PROTEIN" in head),
                     site_residue=seq[pos - 1], site_position=pos, length_aa=len(seq)))
with open(RES / "refseq_apoc3.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)
q = DATA / "wild-mammal-knockouts" / "apoc3_leafnosed" / "dl" / "queries" / "P02656.fasta"
(RES / "P02656.fasta").write_text(q.read_text())
