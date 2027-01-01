#!/usr/bin/env python3
"""Exact genomic copies of the RPL22 canonical and NJ junction sequences, and the protein change made by the NJ.

The exon 2 and exon 3 sequences come from hg38 at the GENCODE v44 MANE Select exons of RPL22 (minus strand). For each
half-length k (12, 16, 20, 24 nt; spanning k-mers of 24 to 48 nt), the canonical junction k-mer is the last k nt of
exon 2 joined to the first k nt of exon 3, and the NJ k-mer joins exon 2 to exon 3 without its first 6 nt. Every
primary hg38 chromosome is scanned on both strands for exact matches, and each hit is annotated with overlapping
GENCODE genes. Reads that span the canonical junction can therefore align without a splice to other loci, while reads
spanning the NJ cannot.
Outputs (results/): junction_kmer_copies.tsv, junction_kmer_hits.tsv, nj_protein.tsv."""
import gzip
import os
import re

import polars as pl
from pyfaidx import Fasta

from rpl import CAN, NJ, PUBLIC, write_tsv

GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
FA = PUBLIC / "hg38" / "hg38.fa"
PRIMARY = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
SCAN = os.environ.get("RPL22_KMER_TEST_CHROMS", ",".join(PRIMARY)).split(",")   # test slice; default all
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


attr = lambda a, k: (re.search(k + r' "?([^";]+)"?;', a) or [None, None])[1]
exons, cds, genes = {}, {}, []
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.rstrip("\n").split("\t")
        if x[2] == "gene" and x[0] in PRIMARY:
            genes.append((x[0], int(x[3]), int(x[4]), x[6], attr(x[8], "gene_name"), attr(x[8], "gene_type")))
        elif x[2] in ("exon", "CDS") and 'gene_name "RPL22";' in x[8] and "MANE_Select" in x[8]:
            n = int(attr(x[8], "exon_number"))
            (exons if x[2] == "exon" else cds)[n] = (x[0], int(x[3]), int(x[4]), x[6])
if sorted(exons) != [1, 2, 3, 4] or any(v[3] != "-" for v in exons.values()):
    raise SystemExit(f"unexpected RPL22 MANE exons: {exons}")
# the junctions must join exon 2's donor to exon 3's acceptor (canonical) or 6 nt inside exon 3 (NJ)
if exons[2][1] != CAN[1] + 1 or exons[3][2] != CAN[0] - 1 or NJ[0] != CAN[0] - 6:
    raise SystemExit("junction coordinates do not match the MANE exons")

fa = Fasta(str(FA), as_raw=True, sequence_always_upper=True)
seq = lambda c, s, e: fa[c][s - 1:e]
ex2 = rc(seq(*exons[2][:3]))
ex3 = rc(seq(*exons[3][:3]))
ex3nj = ex3[6:]
print("exon 2 length", len(ex2), "exon 3 length", len(ex3), "first 6 nt of exon 3", ex3[:6], flush=True)

# protein change: MANE CDS with and without the first 6 nt of exon 3
CODE = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
translate = lambda s: "".join(CODE[s[i:i + 3]] for i in range(0, len(s) - 2, 3))
parts = [rc(seq(*cds[n][:3])) for n in sorted(cds)]
can_cds = "".join(parts)
off3 = sum(len(p) for p, n in zip(parts, sorted(cds)) if n < 3)   # CDS offset of the first base of exon 3
nj_cds = can_cds[:off3] + can_cds[off3 + 6:]
p_can, p_nj = translate(can_cds), translate(nj_cds)
# GENCODE CDS features exclude the stop codon, so neither translation should contain a stop
if not (len(p_can) - len(p_nj) == 2 and "*" not in p_can and "*" not in p_nj and len(can_cds) % 3 == 0):
    raise SystemExit("unexpected NJ translation")
i = next(k for k in range(len(p_nj)) if p_can[k] != p_nj[k])
# the two residues lost: find the deleted pair that turns the canonical protein into the NJ protein
dels = [k for k in range(len(p_can) - 1) if p_can[:k] + p_can[k + 2:] == p_nj]
write_tsv(pl.DataFrame([dict(protein_length_canonical=len(p_can), protein_length_nj=len(p_nj),
                             exon3_first6=ex3[:6], cds_offset_exon3=off3, first_diff_residue=i + 1,
                             deleted_positions=";".join(f"{k + 1}-{k + 2}" for k in dels),
                             deleted_residues=";".join(p_can[k:k + 2] for k in dels),
                             context_canonical=p_can[max(0, i - 8):i + 10], context_nj=p_nj[max(0, i - 8):i + 8])]),
          "nj_protein.tsv")

probes = {}
for k in (12, 16, 20, 24):
    probes[("canonical", 2 * k)] = ex2[-k:] + ex3[:k]
    probes[("NJ", 2 * k)] = ex2[-k:] + ex3nj[:k]
hits = []
for chrom in SCAN:
    s = fa[chrom][:]
    for (kind, L), p in probes.items():
        for strand, q in (("+", p), ("-", rc(p))):
            j = s.find(q)
            while j >= 0:
                hits.append((kind, L, chrom, j + 1, j + L, strand))
                j = s.find(q, j + 1)
    print("scanned", chrom, flush=True)
    del s

gidx = {}
for c, a, b, st, nm, ty in genes:
    gidx.setdefault(c, []).append((a, b, nm, ty))
rows = []
for kind, L, chrom, a, b, strand in hits:
    ov = [(nm, ty) for (ga, gb, nm, ty) in gidx.get(chrom, []) if ga <= b and gb >= a]
    rows.append(dict(kind=kind, kmer_len=L, chrom=chrom, start=a, end=b, strand=strand,
                     genes=";".join(sorted(f"{nm}:{ty}" for nm, ty in ov))))
H = pl.DataFrame(rows, schema={"kind": pl.Utf8, "kmer_len": pl.Int64, "chrom": pl.Utf8, "start": pl.Int64,
                               "end": pl.Int64, "strand": pl.Utf8, "genes": pl.Utf8}).sort("kind", "kmer_len", "chrom", "start")
write_tsv(H, "junction_kmer_hits.tsv")
cnt = [dict(kind=kind, kmer_len=L, sequence=p, n_copies=H.filter((pl.col("kind") == kind) & (pl.col("kmer_len") == L)).height,
            n_in_processed_pseudogene=H.filter((pl.col("kind") == kind) & (pl.col("kmer_len") == L)
                                               & pl.col("genes").str.contains("processed_pseudogene")).height)
       for (kind, L), p in probes.items()]
C = pl.DataFrame(cnt).sort("kind", "kmer_len")
write_tsv(C, "junction_kmer_copies.tsv")
with pl.Config(tbl_rows=100, tbl_width_chars=200, fmt_str_lengths=60):
    print(C)
    print(H.filter(pl.col("kmer_len") == 24))
