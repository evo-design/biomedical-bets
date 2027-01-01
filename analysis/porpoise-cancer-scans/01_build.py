#!/usr/bin/env python3
"""Step 01: map Compton et al. 2025 mammals to TOGA hg38 assemblies and parse gene status and ortholog counts.

For each Compton mammal, the TOGA assembly of the same species (exact name, then a subspecies of it, then a listed
synonym) with the highest contig N50 is used. Every whale, dolphin, porpoise, and hippopotamus assembly is also parsed
for the lineage check. Writes results/species_map.tsv and, under DATA/porpoise-cancer-scans/work/, the gene-by-assembly
matrices of TOGA status (I, PI, UL, L, M, PM) and of the number of query orthologs per human gene.
"""
import gzip
import sys

import pandas as pd

from common import RES, SYN, TOGA, WORK, HERE, compton, overview

WORK.mkdir(parents=True, exist_ok=True)
RES.mkdir(exist_ok=True)

lst = pd.read_csv(HERE / "toga_assemblies.tsv", sep="\t")
dirs = dict(zip(lst.assembly, lst.dir))
ov = overview()
ov["sp"] = ov["Species"].str.strip().str.replace(" ", "_")
ov["binom"] = ov["sp"].str.split("_").str[:2].str.join("_")
ov["sN50"] = pd.to_numeric(ov["scaffold N50 (bp)"], errors="coerce")

c = compton()
c = c[c.Class == "Mammalia"].copy()
rows = []
for sp in c.sp:
    cand, rule = ov[ov.sp == sp], "exact"
    if cand.empty:
        cand, rule = ov[(ov.binom == sp) & (ov.sp != ov.binom)], "subspecies"
    if cand.empty and sp in SYN:
        cand, rule = ov[ov.sp == SYN[sp]], "synonym"
    if cand.empty:
        rows.append(dict(sp=sp, asm=None, rule="none"))
        continue
    cand = cand[cand.asm.isin(dirs)]
    if cand.empty:
        raise SystemExit(f"{sp}: TOGA lists an assembly but toga_assemblies.tsv has no folder for it")
    best = cand.sort_values(["cN50", "sN50"], ascending=False).iloc[0]
    rows.append(dict(sp=sp, asm=best.asm, rule=rule, cN50=best.cN50, toga_sp=best.sp, n_asm=len(cand)))
mp = pd.DataFrame(rows).sort_values("sp")
mp.to_csv(RES / "species_map.tsv", sep="\t", index=False)
print(mp.rule.value_counts().to_string(), flush=True)


def parse(asm):
    d = TOGA / dirs[asm]
    st = {}
    with gzip.open(d / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                _, g, s = line.rstrip("\n").split("\t")[:3]
                if g in st and st[g] != s:
                    print("WARNING conflicting GENE status", asm, g, st[g], s, file=sys.stderr)
                st[g] = s
    if not st:
        raise SystemExit(f"no GENE lines in {d}")
    oc = pd.read_csv(d / "orthologsClassification.tsv.gz", sep="\t", usecols=["t_gene", "q_gene", "orthology_class"])
    oc = oc[oc.orthology_class != "one2zero"]
    return pd.Series(st, name=asm), oc.groupby("t_gene").q_gene.nunique().rename(asm)


need = sorted(set(mp.asm.dropna()) | {a for a, d in dirs.items() if d.startswith("Whippomorpha/")})
S, N = zip(*(parse(a) for a in need))
S = pd.concat(S, axis=1).sort_index()
N = pd.concat(N, axis=1).sort_index()
S.to_csv(WORK / "status.tsv.gz", sep="\t")
N.to_csv(WORK / "nq.tsv.gz", sep="\t")
pd.Series([a for a in need if dirs[a].startswith("Whippomorpha/")]).to_csv(
    WORK / "whippomorpha_assemblies.txt", index=False, header=False)
print("status matrix", S.shape, "ortholog-count matrix", N.shape)
