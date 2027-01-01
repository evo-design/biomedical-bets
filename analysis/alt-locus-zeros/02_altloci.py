"""Are the genes lost from the deposited matrix the genes duplicated on GRCh38 alternate-locus scaffolds?

The submitters report aligning to the Ensembl release 76 top-level assembly and counting uniquely aligned reads.
Ensembl's top-level GRCh38 includes alternate-locus scaffolds (CHR_*) that repeat parts of the primary chromosomes,
so a read from a gene with a copy there aligns twice and is not counted as unique. From the release 76 GTF, a primary
gene has an alternate-locus copy when a gene of the same name is annotated on a CHR_* scaffold (unplaced GL/KI
contigs excluded). Symbols are matched through NCBI gene_info Ensembl cross-references, falling back to the Ensembl
gene name. Among genes with at least 1,000 NCBI counts, the share lost (fold change >= 10) is compared between genes
with and without such a copy, genome-wide, outside 6p21 and within 6p21. The same test is repeated with the release
85 GTF of patches, haplotypes and scaffolds.
Writes results/altloci_genes_e76.tsv, results/altloci_scaffolds.tsv and results/altloci.json.
"""
import gzip
import json
import re

import pandas as pd
from scipy import stats

from common import DATA, RES, gene_info

ATTR = re.compile(r'(gene_id|gene_name|gene_biotype) "([^"]+)"')


def gtf_genes(fn):
    rows = []
    with gzip.open(DATA / "ref" / fn, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            a = line.split("\t", 9)
            if a[2] != "gene":
                continue
            d = dict(ATTR.findall(a[8]))
            rows.append((a[0], int(a[3]), int(a[4]), d.get("gene_id"), d.get("gene_name"), d.get("gene_biotype")))
    return pd.DataFrame(rows, columns=["seq", "start", "end", "gene_id", "name", "biotype"])


gi = gene_info()
gi["ens"] = gi.dbXrefs.str.findall(r"Ensembl:(ENSG\d+)")
gx = gi.explode("ens").dropna(subset=["ens"])
ens2sym = gx.groupby("ens").Symbol.agg(lambda s: s.iloc[0] if s.nunique() == 1 else None).dropna()
g = pd.read_table(RES / "genes.tsv", index_col=0)
g["region_6p21"] = g.region_6p21.astype(bool)


def fisher(df, col):
    a = int((df[col] & df.lost).sum()); b = int(df[col].sum())
    c = int((~df[col] & df.lost).sum()); d = int((~df[col]).sum())
    OR, p = stats.fisher_exact([[a, b - a], [c, d - c]])
    return dict(alt_lost=a, alt_n=b, other_lost=c, other_n=d, frac_alt=a / b, frac_other=c / d,
                ratio=(a / b) / (c / d), OR=float(OR), P=float(p))


out = {}
for tag, fn in [("e76", "Homo_sapiens.GRCh38.76.gtf.gz"), ("e85", "Homo_sapiens.GRCh38.85.chr_patch_hapl_scaff.gtf.gz")]:
    e = gtf_genes(fn)
    seq = e.seq.astype(str)
    primary = seq.str.fullmatch(r"([0-9]+|X|Y|MT)")
    alt = ~primary & ~seq.str.match(r"^(GL|KI)")
    alt_names = set(e.loc[alt, "name"])
    prim = e[primary].copy()
    prim["alt_copy"] = prim.name.isin(alt_names)
    prim["symbol"] = prim.gene_id.map(ens2sym).fillna(prim.name)
    altsym = prim.groupby("symbol").alt_copy.any()
    t = g.copy()
    t["alt_copy"] = altsym.reindex(t.index)
    ex = t[t.expressed & t.alt_copy.notna()].copy()
    ex["alt_copy"] = ex.alt_copy.astype(bool)
    r = {"alt_scaffolds": int(seq[alt].nunique()), "primary_genes": int(len(prim)),
         "primary_genes_with_alt_copy": int(prim.alt_copy.sum()), "expressed_mapped": int(len(ex)),
         "genome_wide": fisher(ex, "alt_copy"), "excluding_6p21": fisher(ex[~ex.region_6p21], "alt_copy"),
         "only_6p21": fisher(ex[ex.region_6p21], "alt_copy")}
    lost = ex[ex.lost]
    r["lost_total"], r["lost_with_alt"] = int(len(lost)), int(lost.alt_copy.sum())
    if tag == "e76":
        ex.to_csv(RES / "altloci_genes_e76.tsv", sep="\t", float_format="%.6g")
        sc = e.loc[alt & e.name.isin(set(lost.index[lost.alt_copy])), "seq"].value_counts()
        sc.rename("lost_genes_named").to_csv(RES / "altloci_scaffolds.tsv", sep="\t", index_label="scaffold")
        r["mhc_scaffolds"] = int(seq[alt].str.contains("MHC").groupby(seq[alt]).any().sum())
        for k in ["TNF", "HLA-DRA", "LTB", "LTA", "HLA-A", "HLA-DPA1", "HLA-DRB1", "HLA-B", "CD74", "CD68", "CCL18", "CCL5"]:
            r[f"gene_{k}"] = None if k not in t.index or pd.isna(t.loc[k, "alt_copy"]) else bool(t.loc[k, "alt_copy"])
    out[tag] = r
json.dump(out, open(RES / "altloci.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
