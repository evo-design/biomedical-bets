#!/usr/bin/env python3
"""Reading-frame consequence of skipping FMO3 exon 6, from the GENCODE v44 MANE Select transcript (ENST00000367755) and
the hg38 genome. Checks the three junction coordinates against the transcript's exons, translates the reference and the
exon-6-skipped coding sequence, and measures how far the premature stop lies upstream of the last exon-exon junction
(more than 50-55 nt predicts nonsense-mediated decay). Also lists GENCODE v44 FMO3 transcripts that contain the exon
5-7 junction. Output: results/frame.json.
"""
import itertools
from pyfaidx import Fasta
from common import *

ex, cds, tx_junc = [], [], {}
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#") or "\tFMO3\t" not in line and 'gene_name "FMO3"' not in line:
            continue
        a = line.rstrip("\n").split("\t")
        if a[2] not in ("exon", "CDS"):
            continue
        tid = a[8].split('transcript_id "')[1].split('"')[0].split(".")[0]
        if a[2] == "exon":
            tx_junc.setdefault(tid, []).append((int(a[3]), int(a[4])))
        if tid == TX:
            (ex if a[2] == "exon" else cds).append((int(a[3]), int(a[4])))
ex.sort()
cds.sort()
if not ex or not cds:
    raise SystemExit("MANE transcript not found in the GTF")
# junction checks (exon numbers 1..9 on the plus strand)
introns = [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]
assert introns[4] == J["inc5"], (introns[4], J["inc5"])           # exon 5 -> exon 6
assert introns[5] == J["inc7"], (introns[5], J["inc7"])           # exon 6 -> exon 7
assert (introns[4][0], introns[5][1]) == J["skip"]                # exon 5 -> exon 7
exon6 = ex[5]
# transcripts with the exon 5-7 junction
with_skip = []
for tid, e in sorted(tx_junc.items()):
    e = sorted(e)
    if any((e[i][1] + 1, e[i + 1][0] - 1) == J["skip"] for i in range(len(e) - 1)):
        with_skip.append(tid)

fa = Fasta(str(FASTA))
seq = lambda a, b: str(fa[CHROM][a - 1:b]).upper()
# GENCODE CDS excludes the stop codon; add it back from the last CDS segment
last = cds[-1]
cds_segs = cds[:-1] + [(last[0], last[1] + 3)]
lens = [b - a + 1 for a, b in cds_segs]
full = "".join(seq(a, b) for a, b in cds_segs)
bases, aas = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
code = {"".join(c): aas[i] for i, c in enumerate(itertools.product(bases, repeat=3))}


def translate(s):
    p = ""
    for i in range(0, len(s) - 2, 3):
        x = code[s[i:i + 3]]
        p += x
        if x == "*":
            break
    return p


wt = translate(full)
assert wt.endswith("*") and full.startswith("ATG")
k6 = cds_segs.index(exon6)
starts = np.cumsum([0] + lens)
mut = full[:starts[k6]] + full[starts[k6 + 1]:]
p = translate(mut)
stop_end = 3 * len(p)                                   # CDS position of the last base of the premature stop
last_junction = sum(l for i, l in enumerate(lens[:-1]) if i != k6)   # CDS position of the last exon-exon junction
prefix = next(i for i in range(min(len(p), len(wt))) if p[i] != wt[i])
res = dict(exon6_start=exon6[0], exon6_end=exon6[1], exon6_len=exon6[1] - exon6[0] + 1,
           exon6_len_mod3=(exon6[1] - exon6[0] + 1) % 3, wt_aa=len(wt) - 1, skip_aa=len(p) - 1,
           identical_prefix_aa=prefix, ptc_upstream_of_last_junction_nt=last_junction - stop_end,
           n_exons=len(ex), gencode_transcripts_with_skip_junction=with_skip)
dump(res, RES / "frame.json")
print(json.dumps(res, indent=1))
