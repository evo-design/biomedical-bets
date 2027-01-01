"""TOGA calls for NPC1L1 across 681 mammal assemblies, and the inactivating mutations shared by every rhinoceros.

Reads DATA/wild-mammal-knockouts/npc1l1_rhinos/toga/<order>/<assembly>/loss_summ_data.tsv.gz (GENE rows: Ensembl gene id and
status) for every assembly in toga_assemblies.tsv, and geneInactivatingMutations.tsv.gz for the 18 Perissodactyla
assemblies (7 rhinoceroses, 4 tapirs, 7 horses, asses, and zebras). Writes

  results/toga_calls.tsv       one row per assembly: order, family, species, contig N50, and the status of NPC1L1
                               and of its paralog NPC1 (I intact, PI partially intact, UL uncertain loss, L lost,
                               M missing, PM partially missing, PG paralogous projection, NA no call)
  results/toga_lesions.tsv     every unmasked inactivating mutation in the NPC1L1 transcript ENST00000289547 in each
                               Perissodactyla assembly
  results/toga_shared.tsv      the mutations found, unmasked, in every rhinoceros assembly
"""
import csv
import gzip
import re
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

T = DATA / "wild-mammal-knockouts" / "npc1l1_rhinos" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

GENES = {"ENSG00000015520": "NPC1L1", "ENSG00000141458": "NPC1"}
TX = "ENST00000289547.NPC1L1"
MUT_ORDERS = ("Perissodactyla",)
FOCAL_FAMILY = "Rhinocerotidae"

overview = {r["Assembly name"]: r for r in csv.DictReader(open(T / "overview.table.tsv"), delimiter="\t")}
assemblies = list(csv.DictReader(open(HERE / "toga_assemblies.tsv"), delimiter="\t"))
if len(assemblies) != 681:
    raise SystemExit(f"expected 681 assemblies, found {len(assemblies)}")


def family(lineage):
    fam = re.findall(r"\b(\w+idae)\b", lineage or "")
    return fam[-1] if fam else ""


def gene_calls(a):
    """GENE-level calls of the two genes in one assembly (files are read in parallel threads; I/O bound)."""
    calls, ngene = {}, 0
    with gzip.open(T / a["order"] / a["dir"] / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                ngene += 1
                p = line.rstrip("\n").split("\t")
                if p[1] in GENES:
                    calls[GENES[p[1]]] = p[2]
    if ngene < 15000:
        raise SystemExit(f"{a['dir']}: only {ngene} GENE rows")
    return calls


with ThreadPoolExecutor(max_workers=4) as ex:
    all_calls = list(ex.map(gene_calls, assemblies))

rows, lesions = [], []
for a, calls in zip(assemblies, all_calls):
    d = T / a["order"] / a["dir"]
    asm = a["dir"].split("__")[-1]
    ov = overview.get(asm, {})
    rows.append({"order": a["order"], "dir": a["dir"], "assembly": asm,
                 "species": ov.get("Species") or a["dir"].split("__")[0].replace("_", " "),
                 "common_name": ov.get("Common name", ""), "family": family(ov.get("Taxonomic Lineage", "")),
                 "accession": ov.get("NCBI accession / source", ""), "contig_n50": ov.get("contig N50 (bp)", ""),
                 "NPC1L1": calls.get("NPC1L1", "NA"), "NPC1": calls.get("NPC1", "NA")})
    if a["order"] in MUT_ORDERS:
        with gzip.open(d / "geneInactivatingMutations.tsv.gz", "rt") as fh:
            for line in fh:
                if not line.startswith(f"# {TX}\t"):
                    continue
                p = line[2:].rstrip("\n").split("\t")
                if len(p) < 8 or not p[2].isdigit():
                    continue          # summary lines (INTACT_PERC ...)
                if p[6] != "unmasked":
                    continue
                lesions.append({"order": a["order"], "dir": a["dir"], "projection": p[1], "exon": int(p[2]),
                                "codon": int(p[3]), "type": p[4], "change": p[5]})

cols = list(rows[0])
rows.sort(key=lambda r: (r["order"], r["dir"]))
with open(RES / "toga_calls.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

lesions.sort(key=lambda r: (r["order"], r["dir"], r["exon"], r["codon"], r["type"], r["change"], r["projection"]))
with open(RES / "toga_lesions.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=["order", "dir", "projection", "exon", "codon", "type", "change"],
                       delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(lesions)

# lesions present (unmasked) in every rhinoceros assembly
focal = sorted(r["dir"] for r in rows if r["family"] == FOCAL_FAMILY)
if len(focal) != 7:
    raise SystemExit(f"expected 7 rhinoceros assemblies, found {len(focal)}")
sets = {d: {(x["exon"], x["codon"], x["type"], x["change"]) for x in lesions if x["dir"] == d} for d in focal}
shared = set.intersection(*sets.values())
with open(RES / "toga_shared.tsv", "w") as fo:
    fo.write("exon\tcodon\ttype\tchange\tn_assemblies\n")
    for e, c, t, ch in sorted(shared, key=lambda x: (x[1], x[0])):
        fo.write(f"{e}\t{c}\t{t}\t{ch}\t{len(focal)}\n")
print("NPC1L1 classes:", dict(Counter(r["NPC1L1"] for r in rows)))
print(f"rhinoceros assemblies {len(focal)}; shared unmasked lesions {len(shared)}")
