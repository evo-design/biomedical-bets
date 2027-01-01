"""Exon and CDS intervals and gene spans (+-1 kb) of the five target genes in the guinea-pig RefSeq annotation.
Usage: align_targets.py <genomic.gff.gz> <targets.tsv> <targets_span.bed>. Fails if a gene is missing."""
import gzip
import re
import sys

gff, out_tsv, out_bed = sys.argv[1:4]
GENES = {"Hhla2", "Tmigd2", "Alb", "Snap25", "Actb"}
rows, spans = set(), {}
with gzip.open(gff, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9:
            continue
        m = re.search(r"(?:^|;)gene=([^;]+)", p[8])
        if not m or m.group(1) not in GENES:
            continue
        g = m.group(1)
        if p[2] == "gene":
            spans[g] = (p[0], int(p[3]), int(p[4]))
        elif p[2] in ("exon", "CDS"):
            rows.add((g, p[2], p[0], int(p[3]), int(p[4])))
missing = GENES - set(spans)
if missing:
    raise SystemExit(f"genes missing from the annotation: {sorted(missing)}")
with open(out_tsv, "w") as o:
    o.write("gene\ttype\tcontig\tstart\tend\n")
    for r in sorted(rows):
        o.write("\t".join(map(str, r)) + "\n")
with open(out_bed, "w") as o:
    for g, (c, s, e) in sorted(spans.items()):
        o.write(f"{c}\t{max(0, s - 1 - 1000)}\t{e + 1000}\t{g}\n")
for g in sorted(GENES):
    print(g, spans[g], "exon rows", sum(1 for r in rows if r[0] == g and r[1] == "exon"))
