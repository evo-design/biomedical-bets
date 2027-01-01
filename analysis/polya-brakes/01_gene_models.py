#!/usr/bin/env python3
"""Parse GENCODE v44 into per-gene transcript models (exons, CDS, tags) for all genes.

Output (DATA/polya-brakes): gene_models.pkl  {gene_name: {"gene_id", "chrom", "strand", "start", "end", "type",
                                                      "tx": {tid: {...}}}}
Also writes analysis/polya-brakes/results/hi3_genes.tsv (ClinGen HI=3 genes, TS score, and whether a canonical
protein-coding transcript was found).
"""
import gzip, re, pickle, sys
from collections import defaultdict
from pathlib import Path
import pandas as pd

from common import GTF, CLINGEN, BIG, RES
RES.mkdir(parents=True, exist_ok=True)
BIG.mkdir(parents=True, exist_ok=True)

re_attr = re.compile(r'(\S+) "([^"]*)"')

genes = {}
tx = {}
n = 0
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        feat = p[2]
        if feat not in ("gene", "transcript", "exon", "CDS", "start_codon", "stop_codon"):
            continue
        attrs = re_attr.findall(p[8])
        a = {}
        tags = []
        for k, v in attrs:
            if k == "tag":
                tags.append(v)
            else:
                a[k] = v
        chrom, s, e, strand = p[0], int(p[3]), int(p[4]), p[6]
        if feat == "gene":
            genes[a["gene_name"]] = genes.get(a["gene_name"]) or {
                "gene_id": a["gene_id"], "chrom": chrom, "strand": strand, "start": s, "end": e,
                "type": a.get("gene_type"), "tx": {}}
            continue
        tid = a["transcript_id"]
        if feat == "transcript":
            tx[tid] = {"gene": a["gene_name"], "gene_id": a["gene_id"], "name": a.get("transcript_name"),
                       "type": a.get("transcript_type"), "tags": tags, "chrom": chrom, "strand": strand,
                       "level": a.get("level"), "tsl": a.get("transcript_support_level"),
                       "exons": [], "cds": [], "start_codon": [], "stop_codon": []}
        elif feat == "exon":
            tx[tid]["exons"].append((s, e))
        elif feat == "CDS":
            tx[tid]["cds"].append((s, e))
        elif feat == "start_codon":
            tx[tid]["start_codon"].append((s, e))
        elif feat == "stop_codon":
            tx[tid]["stop_codon"].append((s, e))
        n += 1

for tid, t in tx.items():
    rev = t["strand"] == "-"
    for k in ("exons", "cds", "start_codon", "stop_codon"):
        t[k] = sorted(t[k], key=lambda x: x[0], reverse=rev)
    g = genes.get(t["gene"])
    if g is None or g["gene_id"] != t["gene_id"]:
        # gene names duplicated across gene_ids (PAR or readthrough); keep the first gene_id only
        continue
    g["tx"][tid] = t

pickle.dump(genes, open(BIG / "gene_models.pkl", "wb"))
print(f"parsed {len(genes)} genes, {len(tx)} transcripts", flush=True)

# ClinGen HI=3
cg = pd.read_csv(CLINGEN, sep="\t", skiprows=5, dtype=str)
cg.columns = [c.lstrip("#") for c in cg.columns]
hi3 = cg[cg["Haploinsufficiency Score"] == "3"].copy()
rows = []
for _, r in hi3.iterrows():
    sym = r["Gene Symbol"]
    g = genes.get(sym)
    can = None
    if g is not None:
        for tid, t in g["tx"].items():
            if "Ensembl_canonical" in t["tags"]:
                can = tid
    can_pc = can is not None and g["tx"][can]["type"] == "protein_coding" and len(g["tx"][can]["cds"]) > 0
    rows.append({"gene": sym, "hi_score": r["Haploinsufficiency Score"], "ts_score": r["Triplosensitivity Score"],
                 "in_gencode": g is not None, "canonical_tx": can, "canonical_protein_coding": can_pc,
                 "n_canonical_exons": len(g["tx"][can]["exons"]) if can else 0,
                 "location": r["Genomic Location"]})
df = pd.DataFrame(rows)
df.to_csv(RES / "hi3_genes.tsv", sep="\t", index=False)
print(f"ClinGen HI=3 genes: {len(df)}; in GENCODE v44: {df.in_gencode.sum()}; canonical protein-coding: {df.canonical_protein_coding.sum()}")
print("missing:", df.loc[~df.in_gencode, "gene"].tolist())
