"""Measure the ABCG8 exon-4 window around human codon 163 in each genome region.

The dog and walrus query loci (4,081 bp each) hold the window of human residues 149-175 (81 bp) at positions 2,001-2,081.
Each query is aligned to each region of assemblies.tsv with minimap2 (-cx asm20 --cs=long); the window ends are mapped
through the alignment, and the window length in the assembly is the distance between them. Inside the window the
conserved left flank L (CAGCTGCTCCC) and right flank R (GAGACCCTGGC) are located where they match exactly; the distance
from the start of L to the start of R is 27 in the intact sequence and 23 with the net 4-base deletion. The allele is
called from the sequence at the site: "deletion" if the window carries CCTGTCTGCGAG (the seal allele), "intact" if it
carries C[CT]AA[CT]CTAAC[CT]GTCCG (dog, walrus, sea lions, fur seal, otters, mink, panda), and "other" otherwise. Writes

  results/windows.tsv   one row per region and query: assembly, contig, strand, window coordinates on the contig
                        (1-based), window length, net indel against the query, minimap2 mapping quality, aligned query
                        span, flank distance, allele at the site, and the window sequence in query orientation
  results/query_windows.tsv  the window of each query locus (dog, walrus)
"""
import csv
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "abcg8_seals"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
MINIMAP2 = os.environ.get("MINIMAP2", "minimap2")
W0, W1 = 2000, 2081           # window in query coordinates, 0-based half-open (positions 2,001-2,081)
L, R = "CAGCTGCTCCC", "GAGACCCTGGC"
DEL_ALLELE, INTACT_ALLELE = "CCTGTCTGCGAG", re.compile("C[CT]AA[CT]CTAAC[CT]GTCCG")
COMP = str.maketrans("ACGTN", "TGCAN")


def read_fasta(path):
    lines = Path(path).read_text().splitlines()
    return lines[0][1:].split()[0], "".join(x.strip() for x in lines[1:]).upper()


def windows(paf_text, region_seq):
    """Yield one record per alignment that covers the query window."""
    for line in paf_text.splitlines():
        f = line.split("\t")
        q0, q1, strand, t0 = int(f[2]), int(f[3]), f[4], int(f[7])
        mapq = int(f[11])
        cs = [x[5:] for x in f[12:] if x.startswith("cs:Z:")][0]
        if not (q0 <= W0 and q1 >= W1):
            continue
        tpos = t0
        qpos, step = (q0, 1) if strand == "+" else (q1 - 1, -1)
        qmap = {}
        for op, s in re.findall(r"([=:*+\-~])([A-Za-z0-9]+)", cs):
            if op == "=":
                for _ in s:
                    qmap[qpos] = tpos
                    qpos += step
                    tpos += 1
            elif op == "*":
                qmap[qpos] = tpos
                qpos += step
                tpos += 1
            elif op == "+":         # bases in the query only
                qpos += step * len(s)
            elif op == "-":         # bases in the target only
                tpos += len(s)
            else:
                raise RuntimeError("unexpected cs operation " + op)
        ends = [qmap.get(W0), qmap.get(W1 - 1)]
        if None in ends:
            raise RuntimeError("window end falls in an indel")
        a, b = sorted(ends)
        seq = region_seq[a:b + 1]
        if strand == "-":
            seq = seq.translate(COMP)[::-1]
        yield dict(strand=strand, w_start0=a, w_end0=b, win_len=b - a + 1, mapq=mapq, q_span=f"{q0 + 1}-{q1}", seq=seq)


def allele(seq):
    has_del, has_intact = DEL_ALLELE in seq, bool(INTACT_ALLELE.search(seq))
    if has_del == has_intact:
        return "other"
    return "deletion" if has_del else "intact"


rows = []
for r in csv.DictReader(open(HERE / "assemblies.tsv"), delimiter="\t"):
    region_path = D / "regions" / f"{r['label']}.fna"
    header, region_seq = read_fasta(region_path)
    acc, span = header.rsplit(":", 1)
    offset = int(span.split("-")[0])
    for q in ("dog", "walrus"):
        paf = subprocess.run([MINIMAP2, "-cx", "asm20", "--cs=long", "-t", "1", str(region_path),
                              str(D / "queries" / f"{q}.fna")], check=True, capture_output=True, text=True).stdout
        hits = list(windows(paf, region_seq))
        if len(hits) != 1:
            raise RuntimeError(f"{r['label']} / {q}: {len(hits)} alignments cover the window")
        h = hits[0]
        i, j = h["seq"].find(L), h["seq"].find(R)
        rows.append(dict(label=r["label"], species=r["species"], common_name=r["common_name"], group=r["group"],
                         tribe_or_family=r["tribe_or_family"], assembly=r["assembly"], query=q, contig=acc,
                         strand=h["strand"], window_start=offset + h["w_start0"], window_end=offset + h["w_end0"],
                         window_len=h["win_len"], net_vs_query=h["win_len"] - (W1 - W0), mapq=h["mapq"],
                         query_span=h["q_span"], flank_distance=(j - i) if i >= 0 and j > i else "NA",
                         allele=allele(h["seq"]), window_seq=h["seq"]))

with open(RES / "windows.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
with open(RES / "query_windows.tsv", "w") as f:
    f.write("query\tcontig\twindow_seq\n")
    for q in ("dog", "walrus"):
        h, s = read_fasta(D / "queries" / f"{q}.fna")
        f.write(f"{q}\t{h}\t{s[W0:W1]}\n")
for r in rows:
    print(r["label"], r["query"], r["window_len"], r["flank_distance"], r["allele"], r["mapq"], r["query_span"])
