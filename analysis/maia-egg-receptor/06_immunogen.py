"""Step 6: could the antibody used to stain eggs and block fusion bind another protein? Identity of its immunogen
(human FCRL3 residues 14-569, the extracellular region given for the monoclonal antibody) to other human FCRL and Fc
gamma receptor proteins and to golden hamster FCRL proteins.

overall = identical positions in a global alignment without end-gap penalties / immunogen length;
domain  = best local alignment of each FCRL3 Ig-like domain (UniProt Q96P31 boundaries) / domain length.
BLOSUM62, gap open -10, extend -0.5 (Biopython PairwiseAligner). Output: results/immunogen_identity.tsv
"""
import pandas as pd
from Bio import Align
from Bio.Align import substitution_matrices

from common import DL, write_tsv

API = DL / "api"
DOMAINS = {"D1": (21, 98), "D2": (99, 182), "D3": (192, 270), "D4": (284, 369), "D5": (383, 470), "D6": (476, 563)}
TARGETS = {"human": ["FCRL1", "FCRL2", "FCRL4", "FCRL5", "FCRL6", "FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "FCGRT"],
           "golden hamster": ["LOC101842634", "Fcrl1", "Fcrl2", "Fcrl6"]}
PREFIX = {"human": "Hsa_", "golden hamster": "Mau_"}


def seq(label):
    return "".join((API / f"seq_{label}.fasta").read_text().strip().splitlines()[1:])


f3 = seq("Hsa_FCRL3")
assert len(f3) == 734 and f3[13] == "R" and f3[568] == "R", "unexpected FCRL3 sequence"
imm = f3[13:569]
mat = substitution_matrices.load("BLOSUM62")


def aligner(mode):
    a = Align.PairwiseAligner()
    a.substitution_matrix = mat
    a.open_gap_score, a.extend_gap_score, a.mode = -10, -0.5, mode
    if mode == "global":
        a.end_gap_score = 0
    return a


AG, AL = aligner("global"), aligner("local")


def identical(aln):
    n = 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        n += sum(x == y for x, y in zip(aln.target[s1:e1], aln.query[s2:e2]))
    return n


rows = []
for sp, names in TARGETS.items():
    for name in names:
        s = seq(PREFIX[sp] + name)
        r = {"species": sp, "protein": name, "length": len(s),
             "immunogen_identity_pct": 100 * identical(AG.align(imm, s)[0]) / len(imm)}
        for d, (a, b) in DOMAINS.items():
            dseq = f3[a - 1:b]
            r[d] = 100 * identical(AL.align(dseq, s)[0]) / len(dseq)
        r["max_domain_pct"] = max(r[d] for d in DOMAINS)
        r["best_domain"] = max(DOMAINS, key=lambda d: r[d])
        rows.append(r)
res = pd.DataFrame(rows).sort_values("immunogen_identity_pct", ascending=False)
write_tsv(res, "immunogen_identity.tsv")
print(res[["species", "protein", "immunogen_identity_pct", "max_domain_pct", "best_domain"]].round(1).to_string(index=False))
