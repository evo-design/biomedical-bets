"""Count reads that contain a junction k-mer. Called by count_run.sh for one SRA run.

Usage: count_hits.py <kmers12.tsv|kmers24.tsv> <hits.txt> <n_reads> <run> <out.tsv>
hits.txt holds the read sequences that grep -F found to contain at least one k-mer.
kmers12: one row per event and junction with raw read counts and the number of distinct read sequences (uniq_seq).
kmers24: one row per run with the reads containing a k-mer of each INSR exon 11 junction.
"""
import collections
import sys

kpath, hits, nreads, run, out = sys.argv[1:6]
rows = [line.rstrip("\n").split("\t") for line in open(kpath)]
header, rows = rows[0], rows[1:]
seqs = [line.strip() for line in open(hits)]
if header == ["event", "junction", "kmer", "orientation"]:
    raw, uniq = collections.Counter(), collections.defaultdict(set)
    for s in seqs:
        for ev, j, k, _ in rows:
            if k in s:
                raw[(ev, j)] += 1
                uniq[(ev, j)].add(s)
    keys = sorted({(ev, j) for ev, j, _, _ in rows})
    with open(out, "w") as f:
        f.write("run\tevent\tjunction\traw\tuniq_seq\tnreads\n")
        for ev, j in keys:
            f.write(f"{run}\t{ev}\t{j}\t{raw[(ev, j)]}\t{len(uniq[(ev, j)])}\t{nreads}\n")
    total = sum(raw.values())
elif header == ["kmer", "junction"]:
    names = ["skip_e12_e10", "inc_e12_e11", "inc_e11_e10"]
    c = dict.fromkeys(names, 0)
    for s in seqs:
        for n in {j for k, j in rows if k in s}:
            c[n] += 1
    with open(out, "w") as f:
        f.write("run\tn_reads\t" + "\t".join(names) + "\n")
        f.write("\t".join(map(str, [run, nreads] + [c[n] for n in names])) + "\n")
    total = sum(c.values())
else:
    raise SystemExit(f"unknown k-mer table header {header}")
if total == 0:
    print(f"WARNING: {run} has no junction k-mer reads among {nreads} reads", file=sys.stderr)
