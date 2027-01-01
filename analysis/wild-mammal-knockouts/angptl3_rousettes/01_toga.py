"""TOGA gene-loss calls for ANGPTL3, ANGPTL8, and DOCK7 (the gene that hosts ANGPTL3 in one of its introns) across the
64 bat assemblies, and the inactivating mutations of ANGPTL3 and ANGPTL8 in fruit bats (Pteropodidae).

Reads DL/toga/overview.table.tsv and, for each bat assembly in toga_bats.tsv, loss_summ_data.tsv.gz and
geneInactivatingMutations.tsv.gz. Mutation positions are codons of the human transcripts TOGA projects:
ENST00000371129 (ANGPTL3, the MANE Select transcript, 460 codons) and ENST00000616433 (ANGPTL8, 198 codons, numbered
like the UniProt sequence Q6UXH0).

Writes
  results/toga_calls.tsv      one row per bat assembly: species, family, subfamily, genus, contig N50, and the gene calls
  results/toga_summary.tsv    calls per gene, in all bats and in fruit bats
  results/lesions.tsv         every inactivating mutation (stop codon, frameshift, splice-site mutation) of ANGPTL3 and
                              ANGPTL8 in fruit bat assemblies, in projections TOGA did not call missing
  results/shared_lesions.tsv  unmasked mutations carried by two or more rousettine assemblies (Rousettus, Eonycteris),
                              with the carriers

TOGA gene classes in the released tables: I intact, PI partially intact, UL uncertain loss, L lost, M missing, PM partially
missing (the paper, Kirilenko et al. 2023, defines the first five; PM appears only in the released tables).
"""
import collections
import csv
import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "angptl3_rousettes" / "dl" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

GENES = {"ENSG00000132855": "ANGPTL3", "ENSG00000130173": "ANGPTL8", "ENSG00000116641": "DOCK7"}
TX = {"ENST00000371129.ANGPTL3": "ANGPTL3", "ENST00000616433.ANGPTL8": "ANGPTL8"}
INACT = {"STOP", "FS_DEL", "FS_INS", "SSM", "SSMD", "SSMA"}
ROUSETTINAE = {"Rousettus", "Eonycteris"}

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
            elif f[0] == "PROJECTION" and f[1].rsplit(".", 1)[0] in TX:
                pcls[f[1]] = f[2]
    row = dict(dir=d, assembly=asm, accession=o["NCBI accession / source"], species=o["Species"], family=fam,
               subfamily=sub, genus=genus, contig_n50=int(o["contig N50 (bp)"]))
    for g in GENES.values():
        row[g] = gcls.get(g, "absent")
    calls.append(row)
    if fam != "Pteropodidae":
        continue
    with gzip.open(DL / "Chiroptera" / d / "geneInactivatingMutations.tsv.gz", "rt") as fh:
        for line in fh:
            if not line.startswith("# "):
                continue
            f = line[2:].rstrip("\n").split("\t")
            if len(f) != 8 or f[0] not in TX or f[4] not in INACT:
                continue
            if pcls.get(f"{f[0]}.{f[1]}") == "M":
                continue
            lesions.append(dict(dir=d, species=o["Species"], genus=genus, gene=TX[f[0]], chain=f[1], exon=int(f[2]),
                                codon=int(f[3]), mut=f[4], change=f[5], masked=f[6]))


def write(name, rows, cols):
    with open(RES / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({c: r[c] for c in cols})


calls.sort(key=lambda r: (r["family"], r["species"], r["assembly"]))
write("toga_calls.tsv", calls, ["dir", "assembly", "accession", "species", "family", "subfamily", "genus", "contig_n50",
                                "ANGPTL3", "ANGPTL8", "DOCK7"])
lesions.sort(key=lambda r: (r["gene"], r["species"], r["dir"], r["exon"], r["codon"], r["mut"], r["change"], r["chain"]))
write("lesions.tsv", lesions, ["dir", "species", "genus", "gene", "chain", "exon", "codon", "mut", "change", "masked"])

summ = []
for g in GENES.values():
    for grp, sel in [("all bats", lambda r: True), ("Pteropodidae", lambda r: r["family"] == "Pteropodidae"),
                     ("Rousettinae", lambda r: r["genus"] in ROUSETTINAE)]:
        c = collections.Counter(r[g] for r in calls if sel(r))
        summ.append(dict(gene=g, group=grp, n=sum(c.values()), **{k: c.get(k, 0) for k in ["I", "PI", "UL", "L", "M", "PM"]}))
write("toga_summary.tsv", summ, ["gene", "group", "n", "I", "PI", "UL", "L", "M", "PM"])

rous = {r["dir"] for r in calls if r["genus"] in ROUSETTINAE}
car = collections.defaultdict(set)
for m in lesions:
    if m["dir"] in rous and m["masked"] == "unmasked":
        car[(m["gene"], m["exon"], m["codon"], m["mut"], m["change"])].add(m["dir"])
sp_of = {r["dir"]: r["species"] for r in calls}
shared = []
for k, v in sorted(car.items(), key=lambda kv: (kv[0][0], -len(kv[1]), kv[0][2])):
    if len(v) >= 2:
        shared.append(dict(gene=k[0], exon=k[1], codon=k[2], mut=k[3], change=k[4], n_carriers=len(v),
                           n_rousettinae=len(rous), carriers=";".join(sorted(sp_of[x] for x in v))))
write("shared_lesions.tsv", shared, ["gene", "exon", "codon", "mut", "change", "n_carriers", "n_rousettinae", "carriers"])
for r in summ:
    print(r)
for r in shared:
    print(r)
