"""Scan a Logan per-run contig FASTA (text on stdin) for the ABCG8 exon-4 site around human codon 163.

For every contig that carries the conserved left flank L and, 15 to 45 bases further on the same strand, the right flank
R, print the run, contig header, strand, the distance from the start of L to the start of R, and the segment with 20
bases on each side. L (CAGCTGCTCCC) and R (GAGACCCTGGC) allow the variants seen in the Phocini genome assemblies
(CAGCCGCGCCC on the left, GAGACTCTGGC on the right). The distance is 27 in the intact dog, walrus, and mink sequence
and 23 in a sequence with the net 4-base deletion. The last line reports how many contigs were read.
Usage: zstd -dc x.contigs.fa.zst | logan_scan.py RUN
"""
import re
import sys

L, R = re.compile("CAGC[CT]GC[GT]CCC"), re.compile("GAGAC[CT]CTGGC")
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
RC_L = re.compile("GGG[AC]GC[AG]GCTG")              # reverse complement of L, for a quick test of each contig
run = sys.argv[1]
print("run\tcontig\tstrand\tdistance\tsegment")


def check(header, seq):
    seq = seq.upper()
    if not (L.search(seq) or RC_L.search(seq)):
        return
    for strand, t in (("+", seq), ("-", seq.translate(COMP)[::-1])):
        for m in L.finditer(t):
            i = m.start()
            n = R.search(t, i + 15, i + 45 + 11)
            if n:
                j = n.start()
                print(f"{run}\t{header}\t{strand}\t{j - i}\t{t[max(0, i - 20):j + 11 + 20]}")


n, header, buf = 0, None, []
for line in sys.stdin:
    if line.startswith(">"):
        if header is not None:
            check(header, "".join(buf))
        header, buf = line[1:].strip(), []
        n += 1
    else:
        buf.append(line.strip())
if header is not None:
    check(header, "".join(buf))
if n == 0:
    raise SystemExit(f"no contigs read for {run}")
print(f"# contigs scanned\t{n}")
