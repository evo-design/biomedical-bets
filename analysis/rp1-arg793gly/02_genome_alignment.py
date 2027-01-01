"""Residue at RP1 793 read directly from genomes: the UCSC Cactus 447-way alignment (241 Zoonomia mammals plus
primate genomes, human reference), independent of gene annotation.

For each aligned genome, the bases in the human coding columns of codons 786-800 are translated (RP1 is on the plus
strand, so alignment columns are in coding orientation). A codon with a gap or N is missing. The residue at 793 is
kept when it passes the same validity rule as the protein calls (common.window_call).

Outputs: results/genome_residues_793.tsv (one row per genome), results/genome_vs_protein.tsv (species called both
ways).
"""
import json

import pandas as pd
from Bio.Seq import Seq

from common import DL, RES, SITE, window_call

d = json.load(open(DL / "ucsc" / "cactus447way_chr8_54626237_54626282.json"))
blocks = d["cactus447way"]
CODON1 = 54626259 - 1 - 3 * 7   # 0-based genomic start of codon 786 (codon 793 starts at 54626259, 1-based)
want = list(range(CODON1, CODON1 + 45))
assert len(blocks) == 1, "codons 786-800 span more than one alignment block"
b = blocks[0]
lines = [l.split() for l in b["mafBlock"].split(";") if l.startswith("s ")]
h = lines[0]
assert h[1].startswith("hg38.chr8") and h[4] == "+"
pos, cols = int(h[2]), {}
for i, ch in enumerate(h[6]):
    if ch != "-":
        if pos in want:
            cols[pos] = i
        pos += 1
cols = [cols[p] for p in want]
hum_nt = "".join(h[6][i] for i in cols).upper()
hum_aa = str(Seq(hum_nt).translate())
assert hum_aa == "SLGAPKKREIGQRDK", hum_aa

hseq = {SITE - 8 + k: hum_aa[k] for k in range(15)}   # human residues 786-800 by 0-based index
rows = []
for f in lines:
    sp = "Homo_sapiens" if f[1].startswith("hg38.") else f[1].split(".")[0]
    nt = "".join(f[6][i] for i in cols).upper()
    aa = "".join(str(Seq(nt[k:k + 3]).translate()) if all(c in "ACGT" for c in nt[k:k + 3]) else "-"
                 for k in range(0, 45, 3))
    m = {SITE - 8 + k: k for k in range(15) if aa[k] != "-"}   # human index (0-based) -> window index
    res, ctx, ident, nongap, valid = window_call(m, hseq, aa)
    rows.append(dict(genome=sp, codon=nt[21:24], res793=res, ctx_786_800=aa, ident_window=ident, nongap_window=nongap,
                     valid=bool(valid) or sp == "Homo_sapiens"))
g = pd.DataFrame(rows).sort_values("genome").reset_index(drop=True)
g.to_csv(RES / "genome_residues_793.tsv", sep="\t", index=False)

# concordance with the protein calls (species present in both, matched on binomial)
p = pd.read_csv(RES / "residues_793.tsv", sep="\t", dtype={"gene_id": str})
p["genome"] = p.species.str.split().str[:2].str.join("_")
both = p[p.valid].merge(g[g.valid], on="genome", suffixes=("_protein", "_genome"))
both[["genome", "accession", "res793_protein", "res793_genome", "codon"]].to_csv(RES / "genome_vs_protein.tsv", sep="\t", index=False)
v = g[g.valid]
print("genomes:", len(g), "valid:", len(v))
print(v.res793.value_counts().to_string())
print("glycine:", ", ".join(v.genome[v.res793 == "G"]))
print("protein vs genome, both valid:", len(both), "agree:", int((both.res793_protein == both.res793_genome).sum()))
print(both[both.res793_protein != both.res793_genome].to_string())
