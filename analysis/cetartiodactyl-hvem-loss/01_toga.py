"""TOGA calls for TNFRSF14 (HVEM) and its partners across 681 mammal assemblies, and the TNFRSF14 inactivating
mutations of every assembly.

Reads DATA/cetartiodactyl-hvem-loss/toga/<order>/<assembly>/loss_summ_data.tsv.gz (GENE rows: Ensembl gene id and
status) and the inactivating-mutation table (geneInactivatingMutations.tsv.gz, or inact_mut_data.txt.gz for the 21
primate assemblies that distribute it under that name) for every assembly in toga_assemblies.tsv. Writes

  results/toga_calls.tsv     one row per assembly: order, group, family, species, and the gene-level class of TNFRSF14,
                             BTLA, CD160, TNFSF14 (LIGHT), and LTBR (I intact, PI partially intact, UL uncertain loss,
                             L lost, M missing, PM partially missing, PG paralogous projection, NA no call)
  results/toga_lesions.tsv   every inactivating mutation listed for the TNFRSF14 transcript ENST00000355716, with
                             TOGA's masked/unmasked flag, in every assembly that has a TNFRSF14 projection
  results/toga_projected.tsv assemblies with a TNFRSF14 projection in the mutation table, and whether each carries the
                             exon-3 codon-89 one-base deletion
"""
import csv
import gzip
import re
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

T = DATA / "cetartiodactyl-hvem-loss" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

GENES = {"ENSG00000157873": "TNFRSF14", "ENSG00000186265": "BTLA", "ENSG00000117281": "CD160",
         "ENSG00000125735": "TNFSF14", "ENSG00000111321": "LTBR"}
TX = "ENST00000355716.TNFRSF14"
CETART = ("Ruminantia", "Suina", "Tylopoda", "Whippomorpha")
SHARED = (3, 89, "FS_DEL", "-1")       # exon, codon, type, change

overview = {r["Assembly name"]: r for r in csv.DictReader(open(T / "overview.table.tsv"), delimiter="\t")}
assemblies = list(csv.DictReader(open(HERE / "toga_assemblies.tsv"), delimiter="\t"))
if len(assemblies) != 681:
    raise SystemExit(f"expected 681 assemblies, found {len(assemblies)}")


def family(lineage):
    fam = re.findall(r"\b(\w+idae)\b", lineage or "")
    return fam[-1] if fam else ""


def mutfile(a):
    d = T / a["order"] / a["dir"]
    for name in ("geneInactivatingMutations.tsv.gz", "inact_mut_data.txt.gz"):
        if (d / name).exists():
            return d / name
    raise SystemExit(f"{a['dir']}: no inactivating-mutation table")


def read_assembly(a):
    """Gene-level calls of the five genes and the TNFRSF14 mutation lines of one assembly (I/O bound; threads)."""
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
    projected, muts = False, []
    with gzip.open(mutfile(a), "rt") as fh:
        for line in fh:
            if TX not in line:
                continue
            if line.startswith("GENE:"):
                projected = True
                continue
            p = line[2:].rstrip("\n").split("\t")
            if not p[0].startswith(TX) or len(p) < 8 or not p[2].isdigit():
                continue          # summary lines (INTACT_PERC ...)
            muts.append({"projection": p[1], "exon": int(p[2]), "codon": int(p[3]), "type": p[4], "change": p[5],
                         "mask": p[6], "mut_id": p[7]})
    return calls, projected or bool(muts), muts


with ThreadPoolExecutor(max_workers=4) as ex:
    parsed = list(ex.map(read_assembly, assemblies))

rows, lesions, proj = [], [], []
for a, (calls, projected, muts) in zip(assemblies, parsed):
    asm = a["dir"].split("__")[-1]
    ov = overview.get(asm, {})
    group = a["order"] if a["order"] in CETART else "other"
    rows.append({"order": a["order"], "group": group, "dir": a["dir"], "assembly": asm,
                 "species": ov.get("Species") or a["dir"].split("__")[0].replace("_", " "),
                 "common_name": ov.get("Common name", ""), "family": family(ov.get("Taxonomic Lineage", "")),
                 "accession": ov.get("NCBI accession / source", ""), "contig_n50": ov.get("contig N50 (bp)", ""),
                 **{g: calls.get(g, "NA") for g in GENES.values()}})
    for m in muts:
        lesions.append({"order": a["order"], "group": group, "dir": a["dir"], "assembly": asm, **m})
    if projected:
        has = [m for m in muts if (m["exon"], m["codon"], m["type"], m["change"]) == SHARED]
        proj.append({"order": a["order"], "group": group, "dir": a["dir"], "assembly": asm,
                     "shared_fs": int(bool(has)), "shared_fs_unmasked": int(any(m["mask"] == "unmasked" for m in has))})

rows.sort(key=lambda r: (r["order"], r["dir"]))
with open(RES / "toga_calls.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

lesions.sort(key=lambda r: (r["order"], r["dir"], r["projection"], r["exon"], r["codon"], r["type"], r["change"]))
with open(RES / "toga_lesions.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(lesions[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(lesions)

proj.sort(key=lambda r: (r["order"], r["dir"]))
with open(RES / "toga_projected.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(proj[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(proj)

for g in ("Ruminantia", "Suina", "Tylopoda", "Whippomorpha", "other"):
    sub = [r for r in rows if r["group"] == g]
    print(g, len(sub), dict(Counter(r["TNFRSF14"] for r in sub)))
print("projected, shared frameshift:", {g: (sum(p["shared_fs"] for p in proj if p["group"] == g),
                                        sum(1 for p in proj if p["group"] == g)) for g in sorted({p["group"] for p in proj})})
