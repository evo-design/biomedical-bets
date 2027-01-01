#!/usr/bin/env python3
"""Step 01: parse TOGA (human hg38 reference) gene-level loss classes for every assembly into one long table.

Inputs:  DL/toga_hg38/<clade>/<species_dir>/loss_summ_data.tsv.gz and overview.table.tsv (toga_assemblies.txt lists
         the 681 assembly folders).
Outputs: WORK/toga/gene_status_long.parquet (assembly, ensg, status; GENE rows only)
         WORK/toga/assemblies.tsv (one row per assembly folder, joined to overview.table.tsv)
Hard-fails on a missing or unreadable file.
"""
import pandas as pd

from lglib import A, TOGA, WORK

out = WORK / "toga"
out.mkdir(parents=True, exist_ok=True)
dirs = [l.strip() for l in open(A / "toga_assemblies.txt") if l.strip()]
print("assembly folders", len(dirs), flush=True)
rows_s, rows_a = [], []
for p in dirs:
    clade, sd = p.split("/")
    assembly = sd.split("__")[-1]
    f = TOGA / p / "loss_summ_data.tsv.gz"
    df = pd.read_csv(f, sep="\t", header=None, names=["level", "id", "status"], dtype=str)
    g = df[df.level == "GENE"][["id", "status"]].rename(columns={"id": "ensg"})
    if len(g) == 0:
        raise RuntimeError(f"no GENE rows in {f}")
    g["assembly"] = assembly
    rows_s.append(g)
    rows_a.append(dict(clade_dir=clade, species_dir=sd, assembly=assembly, n_genes=len(g),
                       **{f"n_{k}": v for k, v in g.status.value_counts().sort_index().items()}))

S = pd.concat(rows_s, ignore_index=True)[["assembly", "ensg", "status"]]
S.to_parquet(out / "gene_status_long.parquet", index=False)
A_ = pd.DataFrame(rows_a)
ov = pd.read_csv(TOGA / "overview.table.tsv", sep="\t").rename(columns={"Assembly name": "assembly"})
A2 = A_.merge(ov, on="assembly", how="left", indicator=True)
lo = A2[A2._merge == "left_only"].species_dir.tolist()
print(f"assemblies without an overview row ({len(lo)}; species taken from the folder name):", lo, flush=True)
A2.drop(columns="_merge").to_csv(out / "assemblies.tsv", sep="\t", index=False)
print("gene_status rows", len(S), "genes", S.ensg.nunique(), "assemblies", S.assembly.nunique())
print(S.status.value_counts().sort_index().to_string())
