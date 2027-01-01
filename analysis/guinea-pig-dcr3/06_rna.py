"""Guinea pig colon RNA-seq reads over the TNFRSF6B model and its neighbors on mCavPor4.1.

Reads DATA/work/rna_<region>.txt (flag, contig, position, MAPQ, CIGAR of primary alignments with MAPQ >= 20), the
total from DATA/work/colon.q20_total, and the miniprot models in results/calls.tsv and results/rna_regions.tsv.
For each region: reads overlapping it and reads spliced (CIGAR with N). For TNFRSF6B: every splice junction of reads
overlapping the model, matched against the introns of the miniprot model, and per-base coverage over the window
(the model with 3 kb on each side).

Writes results/rna_counts.tsv, results/rna_junctions.tsv, results/rna_coverage.tsv.
"""
import re

import numpy as np
import pandas as pd

from common import RES, WORK

reg = pd.read_csv(RES / "rna_regions.tsv", sep="\t")
calls = pd.read_csv(RES / "calls.tsv", sep="\t")
model = calls[(calls.asm == "cavpor4") & (calls.gene == "TNFRSF6B")].iloc[0]
model_introns = [tuple(map(int, x.split("-"))) for x in model.introns.split(";")] if isinstance(model.introns, str) else []
total = int(open(WORK / "colon.q20_total").read().strip())


def blocks(pos, cigar):
    """Aligned blocks and introns (1-based, inclusive) of one alignment."""
    b, n, p = [], [], pos
    for ln, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        ln = int(ln)
        if op in "M=X":
            b.append((p, p + ln - 1))
            p += ln
        elif op == "D":
            p += ln
        elif op == "N":
            n.append((p, p + ln - 1))
            p += ln
    return b, n


def load(name):
    d = pd.read_csv(WORK / f"rna_{name}.txt", sep="\t", header=None, names=["flag", "contig", "pos", "mapq", "cigar"])
    if d.empty:
        print(f"WARNING: no reads in region {name}")
    return d


rows, junc = [], {}
for _, r in reg.iterrows():
    d = load(r.gene)
    sp = d.cigar.str.contains("N").sum() if len(d) else 0
    rows.append(dict(region=r.gene, contig=r.contig, start=int(r.start), end=int(r.end), length=int(r.end - r.start),
                     reads=len(d), spliced=int(sp), total_q20=total,
                     reads_per_million_per_kb=len(d) / (total / 1e6) / ((r.end - r.start) / 1e3)))
    if r.gene == "TNFRSF6B":
        for _, a in d.iterrows():
            for j in blocks(int(a.pos), a.cigar)[1]:
                junc[j] = junc.get(j, 0) + 1
    if r.gene == "window":
        s, e = int(r.start) + 1, int(r.end)
        cov = np.zeros(e - s + 1, dtype=int)
        for _, a in d.iterrows():
            for x, y in blocks(int(a.pos), a.cigar)[0]:
                x, y = max(x, s), min(y, e)
                if x <= y:
                    cov[x - s:y - s + 1] += 1
        pd.DataFrame(dict(pos=np.arange(s, e + 1), depth=cov)).to_csv(RES / "rna_coverage.tsv", sep="\t", index=False)
C = pd.DataFrame(rows)
C.to_csv(RES / "rna_counts.tsv", sep="\t", index=False)
J = pd.DataFrame([dict(start=a, end=b, reads=n, matches_model_intron=(a, b) in model_introns)
                  for (a, b), n in sorted(junc.items())], columns=["start", "end", "reads", "matches_model_intron"])
J.to_csv(RES / "rna_junctions.tsv", sep="\t", index=False)
print(C.to_string())
print(J.to_string())
print("model introns", model_introns)
