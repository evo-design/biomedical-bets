"""TOGA gene-loss calls for APOC3 and its cluster neighbor APOA1 across the 64 bat assemblies, and the inactivating
mutations of APOC3.

Reads DL/toga/overview.table.tsv and, for each bat assembly in toga_bats.tsv, loss_summ_data.tsv.gz and
geneInactivatingMutations.tsv.gz. Mutation positions are codons of the human MANE Select transcript ENST00000227667
(APOC3, 99 codons), so codon 19 is Arg19 of the human precursor, the residue that the R19X null allele turns into a
stop codon.

Writes
  results/toga_calls.tsv      one row per bat assembly: species, family, subfamily, genus, contig N50, APOC3 and APOA1
  results/toga_summary.tsv    calls per gene, in all bats, in leaf-nosed bats (Phyllostomidae), and in other bats
  results/lesions.tsv         every inactivating APOC3 mutation (stop codon, frameshift, splice-site mutation, missing
                              start codon) in projections TOGA did not call missing
  results/codon19.tsv         assemblies with the unmasked CGA>TGA stop at codon 19, with their subfamilies

TOGA gene classes: I intact, PI partially intact, UL uncertain loss, L lost, M missing, PM partially missing.
"""
import collections
import csv
import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "apoc3_leafnosed" / "dl" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

GENES = {"ENSG00000110245": "APOC3", "ENSG00000118137": "APOA1"}
TX = "ENST00000227667.APOC3"
INACT = {"STOP", "FS_DEL", "FS_INS", "SSM", "SSMD", "SSMA", "START_MISSING"}

ov = {}
with open(DL / "overview.table.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        ov[r["Assembly name"]] = r
dirs = [r["dir"] for r in csv.DictReader(open(HERE / "toga_bats.tsv"), delimiter="\t")]
if len(dirs) != 64:
    raise SystemExit(f"expected 64 bat assemblies, found {len(dirs)}")

calls, lesions = [], []
for d in dirs:
    asm = d.split("__")[-1]
    o = ov[asm]
    lin = [x.strip() for x in o["Taxonomic Lineage"].split(";")]
    fam = next(x for x in lin if x.endswith("idae"))
    sub = next((x for x in lin if x.endswith("inae")), "")
    genus = o["Species"].split()[0]
    gcls, pcls = {}, {}
    with gzip.open(DL / "Chiroptera" / d / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "GENE" and f[1] in GENES:
                gcls[GENES[f[1]]] = f[2]
            elif f[0] == "PROJECTION" and f[1].startswith(TX + "."):
                pcls[f[1]] = f[2]
    calls.append(dict(dir=d, assembly=asm, accession=o["NCBI accession / source"], species=o["Species"], family=fam,
                      subfamily=sub, genus=genus, contig_n50=int(o["contig N50 (bp)"]),
                      APOC3=gcls.get("APOC3", "absent"), APOA1=gcls.get("APOA1", "absent")))
    with gzip.open(DL / "Chiroptera" / d / "geneInactivatingMutations.tsv.gz", "rt") as fh:
        for line in fh:
            if not line.startswith("# " + TX + "\t"):
                continue
            f = line[2:].rstrip("\n").split("\t")
            if len(f) != 8 or f[4] not in INACT:
                continue
            if pcls.get(f"{f[0]}.{f[1]}") == "M":
                continue
            lesions.append(dict(dir=d, species=o["Species"], family=fam, subfamily=sub, genus=genus, chain=f[1],
                                exon=int(f[2]), codon=int(f[3]), mut=f[4], change=f[5], masked=f[6]))


def write(name, rows, cols):
    with open(RES / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({c: r[c] for c in cols})


calls.sort(key=lambda r: (r["family"], r["subfamily"], r["species"], r["assembly"]))
write("toga_calls.tsv", calls, ["dir", "assembly", "accession", "species", "family", "subfamily", "genus", "contig_n50",
                                "APOC3", "APOA1"])
lesions.sort(key=lambda r: (r["family"], r["species"], r["dir"], r["exon"], r["codon"], r["mut"], r["change"], r["chain"]))
write("lesions.tsv", lesions, ["dir", "species", "family", "subfamily", "genus", "chain", "exon", "codon", "mut", "change",
                               "masked"])

summ = []
for g in GENES.values():
    for grp, sel in [("all bats", lambda r: True), ("Phyllostomidae", lambda r: r["family"] == "Phyllostomidae"),
                     ("other bats", lambda r: r["family"] != "Phyllostomidae")]:
        c = collections.Counter(r[g] for r in calls if sel(r))
        summ.append(dict(gene=g, group=grp, n=sum(c.values()), **{k: c.get(k, 0) for k in ["I", "PI", "UL", "L", "M", "PM"]}))
write("toga_summary.tsv", summ, ["gene", "group", "n", "I", "PI", "UL", "L", "M", "PM"])

c19 = sorted({m["dir"] for m in lesions if m["codon"] == 19 and m["mut"] == "STOP" and m["change"] == "CGA->TGA"
              and m["masked"] == "unmasked"})
by_dir = {r["dir"]: r for r in calls}
write("codon19.tsv", [by_dir[d] for d in c19], ["species", "family", "subfamily", "genus", "APOC3", "contig_n50"])
for r in summ:
    print(r)
for d in c19:
    r = by_dir[d]
    print("codon 19 CGA>TGA:", r["species"], r["family"], r["subfamily"], r["APOC3"])
