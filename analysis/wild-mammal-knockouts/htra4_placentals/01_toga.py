"""TOGA gene-loss calls for HTRA4 across 681 mammal assemblies, by clade and species.

Reads DL/toga/<order>/<assembly>/loss_summ_data.tsv.gz (GENE rows) for every assembly in toga_assemblies.tsv and the
species, lineage, and contig N50 of each assembly from overview.table.tsv. Writes

  results/toga_htra4_assemblies.tsv  one row per assembly: order, species, family, clade, contig N50, HTRA4 call
  results/toga_htra4_species.tsv     one row per species (binomial name): the assembly with the largest contig N50 and
                                     its call
  results/toga_htra4_clades.tsv      calls per clade, counted over species (and, for orangutans, over assemblies)

Clades: Cetacea, Pinnipedia (Phocidae, Otariidae, Odobenidae), Sirenia, and Proboscidea from the lineage; Pongo
(orangutans); the comparison groups Hippopotamidae, other Carnivora, other Afrotheria, other great apes (Homo, Pan,
Gorilla), and all other placental mammals. TOGA gene calls: I intact, PI partially intact, UL uncertain loss, L lost,
M and PM missing and partially missing, PG paralogous projection only.
"""
import csv
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "htra4_placentals" / "dl" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
HTRA4 = "ENSG00000169495"
NONPLACENTAL = {"Metatheria", "Prototheria"}

overview = {r["Assembly name"]: r for r in csv.DictReader(open(DL / "overview.table.tsv"), delimiter="\t")}
lineage_of_species = {r["Species"]: r["Taxonomic Lineage"] for r in overview.values()}
assemblies = [r for r in csv.DictReader(open(HERE / "toga_assemblies.tsv"), delimiter="\t")]
if len(assemblies) != 681:
    raise SystemExit(f"expected 681 assemblies, found {len(assemblies)}")


def family(lineage):
    fam = re.findall(r"\b(\w+idae)\b", lineage or "")
    return fam[-1] if fam else ""


def clade(order, species, lineage, fam):
    if species.startswith("Pongo "):
        return "Pongo"
    if "Cetacea" in lineage:
        return "Cetacea"
    if fam in ("Phocidae", "Otariidae", "Odobenidae"):
        return "Pinnipedia"
    if "Sirenia" in lineage:
        return "Sirenia"
    if "Proboscidea" in lineage:
        return "Proboscidea"
    if fam == "Hippopotamidae":
        return "Hippopotamidae"
    if order == "Carnivora":
        return "Other Carnivora"
    if order == "Afrotheria":
        return "Other Afrotheria"
    if fam == "Hominidae":
        return "Other great apes"
    if order in NONPLACENTAL:
        return "Non-placental"
    return "Other placentals"


rows = []
for a in assemblies:
    f = DL / a["order"] / a["dir"] / "loss_summ_data.tsv.gz"
    call, n = None, 0
    with gzip.open(f, "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                n += 1
                p = line.rstrip("\n").split("\t")
                if p[1] == HTRA4:
                    call = p[2]
    if n < 15000:
        raise SystemExit(f"{f}: only {n} GENE rows")
    asm = a["dir"].split("__")[-1]
    ov = overview.get(asm)
    if ov is None:   # newer assemblies (mostly T2T primates) are missing from overview.table.tsv
        print(f"note: {asm} not in overview.table.tsv; species from the directory name, lineage from the same species", file=sys.stderr)
        ov = {}
    species = ov.get("Species") or a["dir"].split("__")[0].replace("_", " ")
    lin = ov.get("Taxonomic Lineage") or lineage_of_species.get(species, "")
    if not lin:
        print(f"warning: no lineage for {a['dir']}", file=sys.stderr)
    fam = family(lin)
    n50 = ov.get("contig N50 (bp)", "")
    rows.append({"order": a["order"], "dir": a["dir"], "assembly": asm, "species": species, "family": fam,
                 "clade": clade(a["order"], species, lin, fam), "contig_n50": int(n50) if str(n50).isdigit() else 0,
                 "htra4": call or "absent"})

cols = ["order", "dir", "assembly", "species", "family", "clade", "contig_n50", "htra4"]
rows.sort(key=lambda r: (r["clade"], r["species"], r["assembly"]))
with open(RES / "toga_htra4_assemblies.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

# one assembly per species (binomial name, so subspecies count once): the largest contig N50, ties broken by name
best = {}
for r in rows:
    k = " ".join(r["species"].split()[:2])
    if k not in best or (r["contig_n50"], r["assembly"]) > (best[k]["contig_n50"], best[k]["assembly"]):
        best[k] = r
species_rows = sorted(best.values(), key=lambda r: (r["clade"], r["species"]))
with open(RES / "toga_htra4_species.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(species_rows)

calls = ["L", "UL", "I", "PI", "M", "PM", "PG", "absent"]
out = []
for unit, items in (("species", species_rows), ("assembly", rows)):
    by = defaultdict(Counter)
    for r in items:
        by[r["clade"]][r["htra4"]] += 1
    for c, cnt in sorted(by.items()):
        out.append([unit, c, sum(cnt.values())] + [cnt[k] for k in calls])
with open(RES / "toga_htra4_clades.tsv", "w") as fo:
    fo.write("\t".join(["unit", "clade", "n"] + calls) + "\n")
    for r in out:
        fo.write("\t".join(map(str, r)) + "\n")
for r in out:
    print("\t".join(map(str, r)))
