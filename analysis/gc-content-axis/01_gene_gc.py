"""Step 01: GC content of each gene's MANE Select exons (UCSC hg38 sequence), and of each chromosome's exons.

Writes results/gene_gc.tsv (symbol, Ensembl ID, chromosome, exon length, exon GC fraction) and
results/chromosome_gc.tsv (GC fraction of all MANE Select exon bases on each chromosome).
"""
import gzip
import re
from collections import defaultdict

import pandas as pd
import pyfaidx

from common import HG38, MANE_GTF, RES, AUTOSOMES, ens_to_symbol

RES.mkdir(parents=True, exist_ok=True)
fa = pyfaidx.Fasta(str(HG38), as_raw=True, sequence_always_upper=True)

PRIMARY = {"chr" + c for c in AUTOSOMES + ["X", "Y"]}
exons, info, skipped = defaultdict(list), {}, set()
with gzip.open(MANE_GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if p[2] != "exon" or 'tag "MANE_Select"' not in p[8]:
            continue
        if p[0] not in PRIMARY:
            skipped.add(p[0])
            continue
        gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]
        name = re.search(r'gene_name "([^"]+)"', p[8]).group(1)
        exons[gid].append((p[0], int(p[3]) - 1, int(p[4])))
        info[gid] = (name, p[0])

if skipped:
    print(f"skipped MANE exons on {len(skipped)} non-primary sequences (fix patches): {sorted(skipped)}")
e2s = ens_to_symbol()
rows = []
for gid in sorted(exons):
    gc = at = 0
    for c, s, e in exons[gid]:
        seq = fa[c][s:e]
        gc += seq.count("G") + seq.count("C")
        at += seq.count("A") + seq.count("T")
    if gc + at == 0:
        raise ValueError(f"no sequence for {gid}")
    name, chrom = info[gid]
    rows.append({"symbol": e2s.get(gid, name), "ensembl": gid, "chr": chrom.replace("chr", ""),
                 "exon_len": gc + at, "exon_gc": round(gc / (gc + at), 6)})
g = pd.DataFrame(rows)
n_all = len(g)
g = g.sort_values(["symbol", "ensembl"]).drop_duplicates("symbol", keep="first")
g.to_csv(RES / "gene_gc.tsv", sep="\t", index=False)
print(f"MANE Select genes {n_all}; unique symbols written {len(g)}")

# Chromosome GC: GC fraction of all MANE Select exon bases on each chromosome (the chromosome's mean coding-gene
# GC, from the same annotation as the gene values)
chrom = (g.assign(gc_bases=g["exon_gc"] * g["exon_len"]).groupby("chr")[["gc_bases", "exon_len"]].sum())
chrom = (chrom["gc_bases"] / chrom["exon_len"]).round(6).rename("gc").reset_index()
chrom = chrom[chrom["chr"].isin(AUTOSOMES + ["X"])]
chrom["order"] = chrom["chr"].map({c: i for i, c in enumerate(AUTOSOMES + ["X"])})
chrom = chrom.sort_values("order").drop(columns="order")
chrom.to_csv(RES / "chromosome_gc.tsv", sep="\t", index=False)
print(chrom.to_string(index=False))
