"""Cut the apolipoprotein cluster (APOA1, APOC3, APOA4, APOA5) out of one genome, using the genome-wide miniprot
alignments.

usage: python3 02_regions.py <genome.fna.gz> <genome-wide.gff> <out.fa> <out.tsv>

The anchor is the best-scoring alignment (miniprot score, ms) of the Phyllostomus discolor APOA4 query, or of the
Myotis myotis or human APOA4 query if the bat query has none; APOC3 lies between APOA1 and APOA4, a few kilobases from
each. The region is the anchor alignment plus 80 kb on each side, clipped at the ends of the contig. The table records
the contig, the region coordinates, its length, the number of N bases, and the anchor alignment. Exits with an error
if no APOA4 alignment exists (a genome without its locus anchor cannot be scored).
"""
import gzip
import re
import sys

genome, gff, out_fa, out_tsv = sys.argv[1:5]
FLANK = 80_000

alns, cur = [], None
with open(gff) as fh:
    for line in fh:
        if line.startswith("##PAF"):
            f = line.rstrip("\n").split("\t")
            tags = {t.split(":")[0]: t.split(":")[-1] for t in f[13:] if t.count(":") >= 2}
            cur = dict(q=f[1], ctg=f[6], tlen=int(f[7]), ts=int(f[8]), te=int(f[9]), ms=int(tags.get("ms", 0)))
        elif "\tmRNA\t" in line and cur is not None:
            m = re.search(r"Identity=([0-9.]+)", line)
            cur["ident"] = float(m.group(1)) if m else float("nan")
            alns.append(cur)
            cur = None

anchor = None
for q in ["APOA4_phydis", "APOA4_myomyo", "APOA4_h"]:
    c = [a for a in alns if a["q"] == q]
    if c:
        anchor = max(c, key=lambda a: (a["ms"], a["ctg"], -a["ts"]))
        break
if anchor is None:
    raise SystemExit(f"no APOA4 alignment in {gff}")
s = max(0, anchor["ts"] - FLANK)
e = min(anchor["tlen"], anchor["te"] + FLANK)

seq, name, buf, found = None, None, [], False
with gzip.open(genome, "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            if name == anchor["ctg"]:
                found = True
                break
            name, buf = line[1:].split()[0], []
        elif name == anchor["ctg"]:
            buf.append(line.strip())
    if name == anchor["ctg"]:
        found = True
if not found:
    raise SystemExit(f"contig {anchor['ctg']} not found in {genome}")
seq = "".join(buf)
if len(seq) != anchor["tlen"]:
    raise SystemExit(f"contig length {len(seq)} differs from miniprot's {anchor['tlen']}")
sub = seq[s:e]
with open(out_fa, "w") as o:
    o.write(f">APO_region|{anchor['ctg']}|{s}|{e}\n")
    for i in range(0, len(sub), 80):
        o.write(sub[i:i + 80] + "\n")
with open(out_tsv, "w") as o:
    o.write("contig\tcontig_len\tregion_start\tregion_end\tregion_len\tn_bases\tanchor_query\tanchor_start\tanchor_end"
            "\tanchor_ident\n")
    o.write(f"{anchor['ctg']}\t{anchor['tlen']}\t{s}\t{e}\t{len(sub)}\t{sub.upper().count('N')}\t{anchor['q']}\t"
            f"{anchor['ts']}\t{anchor['te']}\t{anchor['ident']}\n")
