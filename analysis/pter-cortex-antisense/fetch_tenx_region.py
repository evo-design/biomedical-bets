"""Copy the PTER/C1QL3 region of the public 10x Genomics "Frozen human healthy brain tissue (3k)" multiome
gene-expression BAM by HTTP range requests (pysam), using the published .bai index.

    python3 analysis/pter-cortex-antisense/fetch_tenx_region.py <index.bai> <out.bam>

Writes every record overlapping chr10:16,436,000-16,522,000 (GRCh38) to <out.bam> and indexes it.
"""
import os
import sys

import pysam

URL = "https://cf.10xgenomics.com/samples/cell-arc/1.0.0/human_brain_3k/human_brain_3k_gex_possorted_bam.bam"
bai, out = sys.argv[1], sys.argv[2]
src = pysam.AlignmentFile(URL, "rb", index_filename=bai)
tmp = out + ".part.bam"
dst = pysam.AlignmentFile(tmp, "wb", header=src.header)
n = 0
for r in src.fetch("chr10", 16_436_000, 16_522_000):
    dst.write(r)
    n += 1
dst.close()
if n == 0:
    raise SystemExit("no records fetched from the 10x BAM")
os.replace(tmp, out)
pysam.index(out)
print("records", n)
