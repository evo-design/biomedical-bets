#!/usr/bin/env python3
"""How unique is each RAC1 junction sequence? Processed pseudogenes carry spliced copies of the canonical RAC1
mRNA, so reads across canonical junctions can map equally well to a pseudogene and be lost as multi-mappers, while
junctions that involve exon 3b or the neojunction are absent from them. For each named RAC1 junction, the spliced
sequence of k nt on each side (k = 24 and 38, half of a 48- and a 76-nt read) is compared with every GENCODE v44
RAC1 processed pseudogene (both strands); the smallest Hamming distance over all placements is reported.
Writes results/rac1_pseudogene_identity.tsv and results/rac1_pseudogenes.tsv (the pseudogenes compared)."""
import gzip
import re

import pandas as pd
from pyfaidx import Fasta
from sjg import J, PUBLIC, RES

fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
COMP = str.maketrans("ACGT", "TGCA")
pseudo = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for ln in f:
        if ln.startswith("#"):
            continue
        p = ln.split("\t")
        if p[2] != "gene":
            continue
        m = re.search(r'gene_name "(RAC1P\d+)"', p[8])
        if m and 'gene_type "processed_pseudogene"' in p[8]:
            s = fa[p[0]][int(p[3]) - 1:int(p[4])]
            pseudo.append((m.group(1), s, s.translate(COMP)[::-1]))
pseudo.sort()
assert len(pseudo) >= 5, pseudo
pd.DataFrame({"pseudogene": [p[0] for p in pseudo], "length": [len(p[1]) for p in pseudo]}).to_csv(
    RES / "rac1_pseudogenes.tsv", sep="\t", index=False)

# RAC1 exon and site coordinates (GENCODE v44): the left part of each spliced sequence ends at the donor and the
# right part starts at the acceptor. Exon 3b is short (57 nt), so for junctions that leave exon 3b the left part
# continues into exon 3 through the exon 3 -> 3b junction; a right part that reaches the end of its exon continues into
# the next exon.
EX3 = (6391924, 6392041)
EX3B = (6398662, 6398718)
DOWN = [EX3B, (6400126, 6400188), (6401868, 6402027), (6402316, 6403967)]   # exons 3b, 4, 5, 6 (spliced order)


def left(chrom, donor, k):
    if EX3B[0] <= donor <= EX3B[1]:
        part = fa[chrom][EX3B[0] - 1:donor]
        need = k - len(part)
        return (fa[chrom][EX3[1] - need:EX3[1]] + part) if need > 0 else part[-k:]
    return fa[chrom][donor - k:donor]


def right(chrom, acc, k):
    """k nt of spliced sequence from the acceptor: to the end of its exon, then into the next exon(s). The
    neojunction acceptor lies 25 nt before the end of exon 5, so its right part continues into exon 6."""
    i = next(n for n, (a, b) in enumerate(DOWN) if a <= acc <= b)
    part = fa[chrom][acc - 1:DOWN[i][1]]
    while len(part) < k:
        i += 1
        part += fa[chrom][DOWN[i][0] - 1:DOWN[i][1]]
    return part[:k]


def best(q):
    out = []
    for name, s, r in pseudo:
        d = min(sum(a != b for a, b in zip(q, t[i:i + len(q)])) for t in (s, r) for i in range(len(t) - len(q) + 1))
        out.append((d, name))
    return min(out)


rows = []
for jn in [j for j in J if j.startswith("RAC1")] + ["RAC1_d16_e4"]:
    chrom, s, e = J[jn] if jn in J else ("chr7", 6398678, 6400125)
    for k in (24, 38):
        q = left(chrom, s - 1, k) + right(chrom, e + 1, k)
        d, name = best(q)
        rows.append(dict(junction=jn, start=s, end=e, half_length=k, min_mismatches=d, closest=name))
out = pd.DataFrame(rows).sort_values(["junction", "half_length"]).reset_index(drop=True)
out.to_csv(RES / "rac1_pseudogene_identity.tsv", sep="\t", index=False)
print(out.to_string())

# ---------------------------------------------------------------- can the neojunction be a misplaced alignment?
# Microhomology at the junction: the number of bases by which the split could slide left (last exonic bases before
# the donor equal the last intronic bases before the acceptor) or right (first intronic bases after the donor equal
# the first exonic bases after the acceptor) without changing the spliced sequence. A large slide that reaches an
# annotated or RAC1b junction would make the call ambiguous. Writes results/rac1_neojunction_ends.tsv.
chrom, s, e = J["RAC1_nj"]
gen = fa[chrom]
sl = 0
while gen[s - 2 - sl] == gen[e - 1 - sl]:        # donor-side exonic base vs acceptor-side intronic base
    sl += 1
sr = 0
while gen[s - 1 + sr] == gen[e + sr]:            # donor-side intronic base vs acceptor-side exonic base
    sr += 1
ends = pd.DataFrame([dict(junction="RAC1_nj", start=s, end=e, donor_dinucleotide=gen[s - 1:s + 1],
                          acceptor_dinucleotide=gen[e - 2:e], slide_left=sl, slide_right=sr,
                          exon3b_side_20nt=gen[s - 21:s - 1], exon5_side_20nt=gen[e:e + 20])])
ends.to_csv(RES / "rac1_neojunction_ends.tsv", sep="\t", index=False)
print(ends.T.to_string())
