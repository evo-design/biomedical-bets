#!/usr/bin/env python3
"""GTEx v8 skeletal muscle: TPM of ARHGAP36, the composition-score markers, and the fetal comparators, joined to the
public sample and subject annotations. Reads the 1.6 GB gene TPM matrix in chunks (SLURM step; about 2 minutes).
Output: results/gtex_muscle.tsv (one row per muscle sample)."""
import pandas as pd

from common import DL, GENES, RES

G = DL / "gtex"
sa = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
sa = sa[sa.SMTSD == "Muscle - Skeletal"][["SAMPID", "SMRIN", "SMTSISCH"]].copy()
sp = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa.SAMPID.str.split("-").str[:2].str.join("-")
sa = sa.merge(sp, on="SUBJID", how="left")

f = G / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
hdr = pd.read_csv(f, sep="\t", skiprows=2, nrows=0).columns.tolist()
keep = ["Name", "Description"] + [c for c in hdr if c in set(sa.SAMPID)]
rows = [ch[ch.Description.isin(GENES)] for ch in pd.read_csv(f, sep="\t", skiprows=2, chunksize=4000, usecols=keep)]
sub = pd.concat(rows)
dup = sorted(set(sub.Description[sub.Description.duplicated()]))
if dup:
    raise SystemExit(f"duplicated gene symbols in the GTEx matrix: {dup}")
missing = sorted(set(GENES) - set(sub.Description))
if missing:
    raise SystemExit(f"genes not found in the GTEx matrix: {missing}")
sub = sub.set_index("Description").drop(columns="Name").T
sub.index.name = "SAMPID"
d = sa.set_index("SAMPID").join(sub, how="inner").sort_index()
d = d[["SUBJID", "SEX", "AGE", "DTHHRDY", "SMRIN", "SMTSISCH"] + sorted(GENES)]
d.to_csv(RES / "gtex_muscle.tsv", sep="\t", float_format="%.6g")
print(f"GTEx skeletal muscle: {len(d)} samples with TPM ({len(sa)} in the annotation), {len(GENES)} genes")
