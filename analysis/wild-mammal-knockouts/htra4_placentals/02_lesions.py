"""Inactivating mutations that TOGA reports in HTRA4, and which of them are shared within and between clades.

Reads DL/toga/<order>/<assembly>/geneInactivatingMutations.tsv.gz for the assemblies of the five clades with HTRA4 loss
calls (Cetacea, Pinnipedia, Sirenia, Proboscidea, Pongo; clades as in 01_toga.py) and keeps the unmasked frameshifts
(FS_DEL, FS_INS), premature stops (STOP), splice-site mutations (SSM), and deleted exons of the HTRA4 transcript.
A lesion is identified by exon, codon, type, and change; species are binomial names. A lesion shared by species of more than one family, or by
both orangutan species, points to a single loss in their common ancestor. Writes

  results/toga_htra4_lesions.tsv   one row per lesion and clade: species carrying it, of the species with any
                                   unmasked lesion in that clade; families and suborders (cetaceans) among carriers
  results/toga_lesion_sharing.tsv  lesions shared between each pair of clades
"""
import csv
import gzip
import itertools
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "htra4_placentals" / "dl" / "toga"
RES = HERE / "results"
CLADES = ["Cetacea", "Pinnipedia", "Sirenia", "Proboscidea", "Pongo"]
KEEP = {"FS_DEL", "FS_INS", "STOP", "SSM", "Deleted exon"}

asm = [r for r in csv.DictReader(open(RES / "toga_htra4_assemblies.tsv"), delimiter="\t") if r["clade"] in CLADES]
overview = {r["Assembly name"]: r for r in csv.DictReader(open(DL / "overview.table.tsv"), delimiter="\t")}


def suborder(lineage):
    for s in ("Mysticeti", "Odontoceti"):
        if s in lineage:
            return s
    return ""


carriers = defaultdict(lambda: defaultdict(set))   # clade -> lesion -> species
fams = defaultdict(lambda: defaultdict(set))
subs = defaultdict(lambda: defaultdict(set))
with_any = defaultdict(set)
n_files = 0
for r in asm:
    f = DL / r["order"] / r["dir"] / "geneInactivatingMutations.tsv.gz"
    if not f.exists():   # the TOGA server has no mutation table for some T2T assemblies
        print(f"warning: no mutation table for {r['dir']}; skipped", file=sys.stderr)
        continue
    n_files += 1
    lin = overview.get(r["assembly"], {}).get("Taxonomic Lineage", "")
    with gzip.open(f, "rt") as fh:
        for line in fh:
            if not line.startswith("# ") or ".HTRA4\t" not in line:
                continue
            p = line[2:].rstrip("\n").split("\t")
            if len(p) < 8 or not p[0].endswith(".HTRA4") or p[6] != "unmasked" or p[4] not in KEEP:
                continue
            les = f"{p[2]}:{p[3]}:{p[4]}:{p[5]}"
            c = r["clade"]
            sp = " ".join(r["species"].split()[:2])   # binomial name, as in 01_toga.py
            carriers[c][les].add(sp)
            fams[c][les].add(r["family"])
            subs[c][les].add(suborder(lin))
            with_any[c].add(sp)
print(f"mutation tables read: {n_files}")

with open(RES / "toga_htra4_lesions.tsv", "w") as fo:
    fo.write("clade\tlesion\texon\tcodon\ttype\tchange\tn_species\tn_species_with_lesions\tfamilies\tsuborders\n")
    for c in CLADES:
        for les, sp in sorted(carriers[c].items(), key=lambda x: (-len(x[1]), x[0])):
            e, cod, t, ch = les.split(":", 3)
            fo.write("\t".join([c, les, e, cod, t, ch, str(len(sp)), str(len(with_any[c])), ",".join(sorted(fams[c][les])),
                                ",".join(sorted(s for s in subs[c][les] if s))]) + "\n")

with open(RES / "toga_lesion_sharing.tsv", "w") as fo:
    fo.write("clade_a\tclade_b\tn_shared\tshared\n")
    for a, b in itertools.combinations(CLADES, 2):
        sh = sorted(set(carriers[a]) & set(carriers[b]))
        fo.write(f"{a}\t{b}\t{len(sh)}\t{';'.join(sh)}\n")
for c in CLADES:
    top = sorted(carriers[c].items(), key=lambda x: -len(x[1]))[:3]
    print(c, len(with_any[c]), [(k, len(v), sorted(fams[c][k])) for k, v in top])
