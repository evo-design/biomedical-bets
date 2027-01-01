#!/usr/bin/env python3
"""Ensembl gene ID -> symbol map from GENCODE v44, used by 04_cptac.py to name CPTAC genes (which are keyed by ENSG).

Output: DATA/degraders-on-3p/ensg_map.tsv with no header and columns
  ensg (version stripped), symbol, chrom, start, end, gene_type
one row per GENCODE "gene" record, in GTF order (PAR_Y copies keep the same stripped ID).
"""
import gzip, os, re
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401

GTF = PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz"
OUT = DATA / "degraders-on-3p" / "ensg_map.tsv"
os.makedirs(OUT.parent, exist_ok=True)

n = 0
with gzip.open(GTF, "rt") as f, open(OUT, "w") as fo:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "gene":
            continue
        gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]
        name = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
        gtype = re.search(r'gene_type "([^"]+)"', p[8]).group(1)
        fo.write(f"{gid}\t{name}\t{p[0]}\t{p[3]}\t{p[4]}\t{gtype}\n")
        n += 1
if n == 0:
    raise RuntimeError(f"no gene records parsed from {GTF}")
print(f"wrote {OUT} ({n} genes)")
