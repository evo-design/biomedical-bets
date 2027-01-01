#!/usr/bin/env python3
"""Exact genomic copies of junction-spanning read sequences.

For every junction in results/junction_set.tsv, the 16-mer centred on the junction (8 nt on each side) is searched on
both strands of every primary hg38 chromosome (chr1-22, X, Y, M). Each hit is extended base by base against the spliced
mRNA sequence on both sides, giving the length of exact identity to the left (lm) and right (rm) of the junction point.
A read of length L that spans the junction with a nt on the left (8 <= a <= L - 8, read inside the mature mRNA) has an
exact copy elsewhere in the genome if some hit has lm >= a and rm >= L - a. Such a read can align end to end without a
splice. The absorbable fraction f(L) is the share of these placements that have a copy.
Outputs (results/): kmer_hits.tsv (every hit with lm, rm >= 12 and the GENCODE genes it overlaps), kmer_fraction.tsv
(f(L) per junction and read length), kmer_centred_copies.tsv (copies of the centred 24-, 32-, 40- and 48-mers).
Set SRN_KMER_TEST_CHROMS (comma-separated) to scan a subset of chromosomes for testing."""
import gzip
import os
import re

import numpy as np
import polars as pl
from pyfaidx import Fasta

from srn import PUBLIC, RES, write_tsv

FA = PUBLIC / "hg38" / "hg38.fa"
GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
CHROMS = os.environ.get("SRN_KMER_TEST_CHROMS", ",".join(CHROMS)).split(",")
SEED = 16
HALF = SEED // 2
MIN_OVER = 8
LENGTHS = [24, 32, 36, 40, 44, 48, 50, 56, 60, 65, 70, 75, 76, 80, 90, 100, 125, 150]
CHUNK = 32_000_000
COMP = str.maketrans("ACGTN", "TGCAN")
LUT = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    LUT[ch] = i


def rc(s):
    return s.translate(COMP)[::-1]


def code(s):
    v = 0
    for ch in s:
        v = (v << 2) | "ACGT".index(ch)
    return v


T = pl.read_csv(RES / "junction_set.tsv", separator="\t")
queries = []   # (junction index, orientation, sequence, junction point)
for i, (ctx, c) in enumerate(zip(T["ctx"].to_list(), T["cpos"].to_list())):
    if c < HALF or len(ctx) - c < HALF:
        raise SystemExit(f"junction {T['junction'][i]} too close to the transcript end for the seed")
    queries.append((i, "f", ctx, c))
    queries.append((i, "r", rc(ctx), len(ctx) - c))
seed_map = {}
for qi, (i, o, s, c) in enumerate(queries):
    sd = s[c - HALF:c + HALF]
    if "N" in sd:
        raise SystemExit("N in seed")
    seed_map.setdefault(code(sd), []).append(qi)
seed_codes = np.array(sorted(seed_map), dtype=np.uint32)
print("junctions", T.height, "distinct seeds", len(seed_codes), flush=True)

fa = Fasta(str(FA), as_raw=True, sequence_always_upper=True)
hits = []   # (junction index, chrom, 1-based start of the seed on +, genomic strand of the mRNA copy, lm, rm)
for chrom in CHROMS:
    n = len(fa[chrom])
    for lo in range(0, n, CHUNK):
        hi = min(n, lo + CHUNK + SEED - 1)
        b = LUT[np.frombuffer(fa[chrom][lo:hi].encode(), dtype=np.uint8)]
        m = len(b) - SEED + 1
        if m <= 0:
            continue
        isn = (b == 4).astype(np.int32)
        cs = np.concatenate([[0], np.cumsum(isn)])
        okw = (cs[SEED:SEED + m] - cs[:m]) == 0
        bb = np.where(b == 4, 0, b).astype(np.uint32)
        cd = np.zeros(m, dtype=np.uint32)
        for j in range(SEED):
            cd = (cd << np.uint32(2)) | bb[j:j + m]
        ix = np.minimum(np.searchsorted(seed_codes, cd), len(seed_codes) - 1)
        pos = np.nonzero(okw & (seed_codes[ix] == cd))[0]
        for p in pos.tolist():
            g = lo + p                                   # 0-based start of the seed on the + strand
            wlo = max(0, g - 160)
            win = fa[chrom][wlo:min(n, g + SEED + 160)]
            gs = g - wlo
            for qi in seed_map[int(cd[p])]:
                i, o, s, c = queries[qi]
                lm = HALF
                while c - HALF - (lm - HALF) - 1 >= 0 and gs - (lm - HALF) - 1 >= 0 and \
                        s[c - HALF - (lm - HALF) - 1] == win[gs - (lm - HALF) - 1]:
                    lm += 1
                rm = HALF
                while c + rm < len(s) and gs + SEED + (rm - HALF) < len(win) and \
                        s[c + rm] == win[gs + SEED + (rm - HALF)]:
                    rm += 1
                if o == "f":
                    hits.append((i, chrom, g + 1, "+", lm, rm))
                else:                                    # reverse-complement query: swap sides
                    hits.append((i, chrom, g + 1, "-", rm, lm))
    print("scanned", chrom, len(hits), "hits so far", flush=True)

H = pl.DataFrame(hits, schema=["jidx", "chrom", "pos", "strand", "lm", "rm"], orient="row")

# fraction of junction-spanning placements with an exact genomic copy, per read length
rows = []
for i in range(T.height):
    c, Ls = T["cpos"][i], len(T["ctx"][i])
    h = H.filter(pl.col("jidx") == i)
    lm, rm = h["lm"].to_numpy(), h["rm"].to_numpy()
    for L in LENGTHS:
        a = np.arange(MIN_OVER, L - MIN_OVER + 1)
        a = a[(c - a >= 0) & (c - a + L <= Ls)]
        if len(a) == 0:
            rows.append(dict(jidx=i, L=L, n_place=0, n_abs=0, frac=None))
            continue
        absb = np.array([bool(np.any((lm >= x) & (rm >= L - x))) for x in a]) if len(lm) else np.zeros(len(a), bool)
        rows.append(dict(jidx=i, L=L, n_place=int(len(a)), n_abs=int(absb.sum()), frac=float(absb.mean())))
F = pl.DataFrame(rows)
meta = T.with_row_index("jidx").select(pl.col("jidx").cast(pl.Int64), "gene", "set", "junction", "chrom", "start",
                                        "end", "strand")
F = meta.join(F, on="jidx").drop("jidx").sort("set", "gene", "start", "L")
write_tsv(F, "kmer_fraction.tsv")

# centred k-mer copies (k nt each side), for comparison with exact-match counts of the centred sequence
cc = []
for i in range(T.height):
    h = H.filter(pl.col("jidx") == i)
    for k in (12, 16, 20, 24):
        cc.append(dict(jidx=i, kmer_len=2 * k, n_copies=int(h.filter((pl.col("lm") >= k) & (pl.col("rm") >= k)).height),
                       max_span=int((h["lm"] + h["rm"]).max()) if h.height else 0))
C = meta.join(pl.DataFrame(cc), on="jidx").drop("jidx").filter(pl.col("set") == "core").sort("gene", "start", "kmer_len")
write_tsv(C, "kmer_centred_copies.tsv")

# annotate hits that extend at least 12 nt on both sides with the GENCODE genes they overlap
attr = lambda a, k: (re.search(k + r' "([^"]+)"', a) or [None, None])[1]
genes = {}
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        x = line.split("\t", 9)
        if x[2] == "gene":
            genes.setdefault(x[0], []).append((int(x[3]), int(x[4]), attr(x[8], "gene_name"), attr(x[8], "gene_type")))
HH = H.filter((pl.col("lm") >= 12) & (pl.col("rm") >= 12))
ann = []
for ch, p in zip(HH["chrom"].to_list(), HH["pos"].to_list()):
    ov = sorted({f"{nm}:{ty}" for (a, b, nm, ty) in genes.get(ch, []) if a <= p + SEED - 1 and b >= p})
    ann.append(";".join(ov))
HH = HH.with_columns(pl.Series("genes", ann, dtype=pl.Utf8)).rename(
    {"chrom": "hit_chrom", "pos": "hit_pos", "strand": "hit_strand"})
HH = meta.join(HH, on="jidx").drop("jidx").sort("set", "gene", "start", "hit_chrom", "hit_pos", "hit_strand")
write_tsv(HH, "kmer_hits.tsv")
with pl.Config(tbl_rows=60, tbl_width_chars=200):
    print(C)
    print(F.filter((pl.col("set") == "core") & pl.col("L").is_in([48, 76, 100])).select("junction", "L", "n_place", "frac"))
