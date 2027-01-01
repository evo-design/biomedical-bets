"""Read bowtie2 SAM records (no header) on stdin and write, as FASTQ on stdout, the reads aligned to a panel transcript
with at most 2 mismatches (XM) and MAPQ >= 10, named <label>__<panel gene>__<read>. Usage: align_panel_reads.py <label>"""
import re
import sys

label = sys.argv[1]
comp = str.maketrans("ACGTN", "TGCAN")
n_in = n_out = 0
for line in sys.stdin:
    p = line.split("\t")
    if len(p) < 11 or line.startswith("@"):
        continue
    n_in += 1
    flag = int(p[1])
    if flag & 4:
        continue
    m = re.search(r"\tXM:i:(\d+)", line)
    if m is None:
        raise SystemExit(f"no XM tag in bowtie2 record: {line[:200]}")
    if int(m.group(1)) > 2 or int(p[4]) < 10:
        continue
    seq, qual = p[9], p[10]
    if flag & 16:
        seq, qual = seq.translate(comp)[::-1], qual[::-1]
    sys.stdout.write(f"@{label}__{p[2]}__{p[0]}\n{seq}\n+\n{qual}\n")
    n_out += 1
if n_in == 0:
    print(f"WARNING: no panel alignments for {label}", file=sys.stderr)
print(f"{label}: {n_in} panel alignments, {n_out} kept", file=sys.stderr)
