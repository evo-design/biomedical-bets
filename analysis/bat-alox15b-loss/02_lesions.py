"""Inactivating mutations that TOGA lists for ALOX15B in the 64 bat assemblies.

Reads DL/toga/Chiroptera/<assembly>/geneInactivatingMutations.tsv.gz and keeps the ALOX15B rows that TOGA marks
"unmasked" (mutations it counts as inactivating). Writes results/bat_alox15b_lesions.tsv, one row per bat species,
with its suborder and family, the number of distinct unmasked lesions over all ALOX15B transcripts and projections,
and whether exon 10 (numbered as in the human transcripts) is deleted in any of them. A species with several
assemblies counts once and is called exon-10 deleted if any of its assemblies shows the deletion.
"""
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "bat-alox15b-loss" / "dl" / "toga"
RES = HERE / "results"

asm = [r for r in csv.DictReader(open(RES / "toga_assemblies.tsv"), delimiter="\t") if r["order"] == "Chiroptera"]
if len(asm) != 64:
    raise SystemExit(f"expected 64 bat assemblies, found {len(asm)}")

lesions = defaultdict(set)
ex10 = defaultdict(bool)
info = {}
for a in asm:
    sp = a["binomial"]   # species = binomial, as in 01_toga.py (subspecies rows merge into their species)
    sub = "Yinpterochiroptera" if "Yinpterochiroptera" in a["lineage"] else "Yangochiroptera"
    info[sp] = (sub, a["family"])
    n = 0
    with gzip.open(DL / "Chiroptera" / a["dir"] / "geneInactivatingMutations.tsv.gz", "rt") as fh:
        for line in fh:
            if not line.startswith("# ") or ".ALOX15B\t" not in line:
                continue
            p = line[2:].rstrip("\n").split("\t")
            if len(p) < 8 or not p[0].endswith(".ALOX15B"):
                continue
            n += 1
            tx, proj, exon, codon, kind, change, mask = p[:7]
            if mask != "unmasked":
                continue
            lesions[sp].add((exon, codon, kind, change))
            if kind == "Deleted exon" and exon == "10":
                ex10[sp] = True
    if n == 0:
        print(f"note: no ALOX15B mutation rows in {a['dir']}", flush=True)

with open(RES / "bat_alox15b_lesions.tsv", "w") as fo:
    fo.write("species\tsuborder\tfamily\tn_unmasked_lesions\texon10_deleted\n")
    for sp in sorted(info):
        sub, fam = info[sp]
        fo.write(f"{sp}\t{sub}\t{fam}\t{len(lesions[sp])}\t{int(ex10[sp])}\n")
print(f"bat species {len(info)}; exon 10 deleted in {sum(ex10.values())}")
