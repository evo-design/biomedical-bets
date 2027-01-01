#!/usr/bin/env python3
"""Mapping checks for the L1-MET junction J1 (could J1 be a mapping artefact?).

1. Splice motif of J1 from hg38 (first and last two intronic bases).
2. Uniqueness in hg38 (both strands) of the 25-nt donor flank (last 25 exonic bases before the intron, inside the
   L1PA2), the 25-nt acceptor flank (first 25 bases of L1-MET exon 2) and the 50-nt junction sequence: exact copies,
   and copies with at most one mismatch (seed and extend: any one-mismatch copy of a sequence contains an exact copy
   of one of its two halves).
3. Genomic location of the antisense-oligonucleotide target region claimed in US 12,454,692 B2 (SEQ ID NO:1), and
   RepeatMasker overlap of the L1-MET exon 2 (116724772-116724847).
4. Co-occurrence of J1 with J2 (L1-MET exon 2 to MET exon 3) and use of the alternative L1-MET acceptor
   (116724165-116724692) in placental tissue runs and TCGA tumours, as a check that the reads come from one
   transcript structure shared by tumour and placenta.
Outputs: results/mapping_checks.json."""
import gzip
import json
import pandas as pd
from pyfaidx import Fasta
from common import PUBLIC, RES, BIG, SNAP, J1, MIN_READS, parse_snaptron

R90 = json.load(open(RES / "numbers_power.json"))["R90_host_reads"]

fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), sequence_always_upper=True)
c, s, e, _ = J1
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(x):
    return x.translate(COMP)[::-1]


def seq(a, b):  # 1-based inclusive
    return str(fa[c][a - 1:b])


N = {"donor_dinucleotide": seq(s, s + 1), "acceptor_dinucleotide": seq(e - 1, e)}
donor25 = seq(s - 25, s - 1)
acc25 = seq(e + 1, e + 25)
junc50 = donor25 + acc25
N.update({"donor25": donor25, "acceptor25": acc25})

CHROMS = [k for k in fa.keys() if "_" not in k and k != "chrM"]
genome = {k: str(fa[k]) for k in CHROMS}


def exact_hits(p):
    hits = []
    for k, g in genome.items():
        for q, strand in [(p, "+"), (rc(p), "-")]:
            i = g.find(q)
            while i != -1:
                hits.append((k, i, strand))
                i = g.find(q, i + 1)
    return hits


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def one_mm(p):
    """Copies of p with <= 1 mismatch on either strand (seed with each exact half)."""
    h = len(p) // 2
    found = set()
    for q, strand in [(p, "+"), (rc(p), "-")]:
        for off, part in [(0, q[:h]), (h, q[h:])]:
            for k, g in genome.items():
                i = g.find(part)
                while i != -1:
                    st = i - off
                    w = g[st:st + len(q)]
                    if len(w) == len(q) and hamming(w, q) <= 1:
                        found.add((k, st, strand))
                    i = g.find(part, i + 1)
    return sorted(found)


for lab, p in [("donor25", donor25), ("acceptor25", acc25), ("junction50", junc50)]:
    N[f"{lab}_exact_copies"] = len(exact_hits(p))
    if lab != "donor25":
        hits = one_mm(p)
        N[f"{lab}_copies_le1mm"] = len(hits)
        N[f"{lab}_copies_le1mm_loci"] = [f"{k}:{i + 1}{st}" for k, i, st in hits][:10]
    print(lab, N[f"{lab}_exact_copies"], flush=True)
# the junction sequence itself is absent from the genome as a contiguous sequence (it only exists after splicing)
N["junction50_present_unspliced"] = N["junction50_exact_copies"] > 0

# Target region of the L1-MET antisense oligonucleotides in US 12,454,692 B2 (SEQ ID NO:1, column 3 of the patent)
SEQ1 = "GCAGAAAATGTGCTAGATTGGAGGTGAAGACCCTGGAGCCAGAGAGCCTAGGCTTAGTCCTAGCCCTGCACTGAAG"
hits = exact_hits(SEQ1)
N["patent_seq1_hits"] = [f"{k}:{i + 1}-{i + len(SEQ1)}{st}" for k, i, st in hits]
N["patent_seq1_equals_exon2"] = hits == [(c, 116724771, "+")]

# RepeatMasker over L1-MET exon 2 (116724772-116724847)
rm = pd.read_csv(PUBLIC / "hg38" / "rmsk.txt.gz", sep="\t", header=None, usecols=[5, 6, 7, 9, 10, 11],
                 names=["chrom", "g_start", "g_end", "strand", "rep", "cls"])
x = rm[(rm["chrom"] == c) & (rm["g_start"] < 116724847) & (rm["g_end"] >= 116724772)]
N["exon2_repeats"] = [f"{r.rep} ({r.cls}, {r.g_start + 1}-{r.g_end}, {r.strand})" for r in x.itertuples()]

# co-occurrence with J2 and the alternative acceptor
ms = pd.read_csv(BIG / "met_samples.tsv.gz", sep="\t")
pr = pd.read_csv(RES / "placenta_runs.tsv", sep="\t")
mt = pd.read_csv(BIG / "meta_tcga.tsv.gz", sep="\t")
with gzip.open(SNAP / "junctions" / "MET_locus_srav3h.tsv.gz", "rt") as f:
    sra = parse_snaptron(f.read())
with gzip.open(SNAP / "junctions" / "MET_locus_tcgav2.tsv.gz", "rt") as f:
    tcga = parse_snaptron(f.read())
alt_s, alt_e = 116724165, 116724692
for lab, d, ids in [("placenta_tissue", sra, set(pr[pr.group == "tissue"].rail_id)),
                    ("tcga_tumour", tcga, set(mt[mt.tissue_class == "tumour"].rail_id))]:
    comp = "srav3h" if lab.startswith("placenta") else "tcgav2"
    m = ms[(ms.comp == comp) & ms.rail_id.isin(ids)]
    alt = d[(d.start == alt_s) & (d.end == alt_e)]
    alt = alt.iloc[0].samples if len(alt) else {}
    pos = m[m.J1 >= MIN_READS]
    neg = m[(m.J1 == 0) & (m.H23 >= R90)]
    N[f"{lab}_J1pos_n"] = len(pos)
    N[f"{lab}_J1pos_with_J2_pct"] = round(100 * float((pos.J2 >= 1).mean()), 1)
    N[f"{lab}_J1neg_wp_with_J2_pct"] = round(100 * float((neg.J2 >= 1).mean()), 1) if len(neg) else None
    N[f"{lab}_J1pos_with_alt_acceptor_pct"] = round(100 * float(pos.rail_id.map(lambda i: alt.get(i, 0) >= 1).mean()), 1)
    N[f"{lab}_alt_over_J1_reads"] = round(sum(alt.get(i, 0) for i in m.rail_id) / max(1, int(m.J1.sum())), 3)
json.dump(N, open(RES / "mapping_checks.json", "w"), indent=1)
print(json.dumps(N, indent=1))
