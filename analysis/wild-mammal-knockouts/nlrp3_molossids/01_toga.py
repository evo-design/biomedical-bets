"""TOGA calls for NLRP3 across 681 mammal assemblies, and the inactivating mutations of the free-tailed bats.

Reads DATA/wild-mammal-knockouts/nlrp3_molossids/toga/<order>/<assembly>/loss_summ_data.tsv.gz (GENE rows: Ensembl gene id and
status) for every assembly in toga_assemblies.tsv, and geneInactivatingMutations.tsv.gz for the 64 bat (Chiroptera)
assemblies. Writes

  results/toga_calls.tsv       one row per assembly: order, family, species, contig N50, and the status of NLRP3 and
                               of its paralog NLRP12 (I intact, PI partially intact, UL uncertain loss, L lost,
                               M missing, PM partially missing, PG paralogous projection, NA no call)
  results/toga_lesions.tsv     every unmasked inactivating mutation in the NLRP3 transcript ENST00000391828 in each
                               bat assembly
  results/toga_pairs.tsv       for each pair of free-tailed bat (Molossidae) assemblies, the mutations that both carry,
                               unmasked and identical (exon, codon, type, change), and whether all three carry them
  results/toga_lesions_molossid_alltx.tsv   every unmasked inactivating mutation in each NLRP3 transcript that TOGA
                               projects (not only ENST00000391828) in the three free-tailed bat assemblies
"""
import csv
import gzip
import itertools
import re
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

T = DATA / "wild-mammal-knockouts" / "nlrp3_molossids" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

GENES = {"ENSG00000162711": "NLRP3", "ENSG00000142405": "NLRP12"}
TX = "ENST00000391828.NLRP3"
MUT_ORDERS = ("Chiroptera",)
FOCAL_FAMILY = "Molossidae"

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
                 "NLRP3": calls.get("NLRP3", "NA"), "NLRP12": calls.get("NLRP12", "NA")})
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

# lesions shared by pairs of free-tailed bat assemblies
focal = sorted(r["dir"] for r in rows if r["family"] == FOCAL_FAMILY)
if len(focal) != 3:
    raise SystemExit(f"expected 3 Molossidae assemblies, found {len(focal)}")

# every NLRP3 transcript in the free-tailed bats (to see whether a shared mutation holds across transcript models)
alltx = []
for d in focal:
    order = next(r["order"] for r in rows if r["dir"] == d)
    with gzip.open(T / order / d / "geneInactivatingMutations.tsv.gz", "rt") as fh:
        for line in fh:
            if not line.startswith("# ENST"):
                continue
            p = line[2:].rstrip("\n").split("\t")
            if not p[0].endswith(".NLRP3") or len(p) < 8 or not p[2].isdigit() or p[6] != "unmasked":
                continue
            alltx.append({"dir": d, "transcript": p[0], "projection": p[1], "exon": int(p[2]), "codon": int(p[3]),
                          "type": p[4], "change": p[5]})
if not any(x["transcript"] == TX for x in alltx):
    raise SystemExit(f"no {TX} rows among the free-tailed bat mutations")
alltx.sort(key=lambda r: (r["transcript"], r["dir"], r["exon"], r["codon"], r["type"], r["change"], r["projection"]))
with open(RES / "toga_lesions_molossid_alltx.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(alltx[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(alltx)
sets = {d: {(x["exon"], x["codon"], x["type"], x["change"]) for x in lesions if x["dir"] == d} for d in focal}
in_all = set.intersection(*sets.values())
with open(RES / "toga_pairs.tsv", "w") as fo:
    fo.write("assembly_a\tassembly_b\texon\tcodon\ttype\tchange\tin_all_three\n")
    for a, b in itertools.combinations(focal, 2):
        for e, c, t, ch in sorted(sets[a] & sets[b], key=lambda x: (x[0], x[1])):
            fo.write(f"{a}\t{b}\t{e}\t{c}\t{t}\t{ch}\t{int((e, c, t, ch) in in_all)}\n")
print("NLRP3 classes:", dict(Counter(r["NLRP3"] for r in rows)))
print("Molossidae:", {d: len(s) for d, s in sets.items()}, "shared by all three:", len(in_all))
