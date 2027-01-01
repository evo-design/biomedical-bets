#!/usr/bin/env python3
"""Step 5: protein-coding genes in the TESPA1 window (GENCODE v44, GRCh38), for the locus map in Fig. 2A.

Writes results/genes_locus.tsv (gene, start, end, strand) for genes overlapping chr12:54.4-56.7 Mb.
"""
import gzip
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import PUBLIC  # noqa: E402

LO, HI = 54_400_000, 56_700_000
rows = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if not line.startswith("chr12\t"):
            continue
        f = line.split("\t", 9)
        if f[2] != "gene" or 'gene_type "protein_coding"' not in f[8]:
            continue
        s, e = int(f[3]), int(f[4])
        if e < LO or s > HI:
            continue
        name = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
        rows.append({"gene": name, "start": s, "end": e, "strand": f[6]})
genes = pd.DataFrame(rows).sort_values(["start", "gene"]).reset_index(drop=True)
for g in ("TESPA1", "ERBB3", "SMARCC2", "IL23A"):
    if g not in set(genes.gene):
        raise RuntimeError(f"{g} not found in GENCODE window")
genes.to_csv(HERE / "results" / "genes_locus.tsv", sep="\t", index=False)
print(f"{len(genes)} protein-coding genes; " + ", ".join(f"{g}" for g in genes.gene))
