"""Two NCBI RefSeq records that bear on F11 in bats.

1. The protein models of the Raegyp2.0 assembly of the Egyptian fruit bat (a second individual, not the assembly
   that TOGA used): every model named coagulation factor XI or plasma kallikrein, with its length and whether NCBI
   flags it as low quality.
2. The F11 model of Miniopterus natalensis (XP_087669555): its length, the low-quality flag, and the number of genomic
   stop codons NCBI corrected to build it.

Writes results/refseq_models.tsv and results/miniopterus_f11.tsv.
"""
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "f11_bats" / "dl" / "refseq"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

recs, name, buf = [], None, []
with gzip.open(DL / "GCF_001466805.2_protein.faa.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"):
            if name:
                recs.append((name, len("".join(buf))))
            name, buf = line[1:].rstrip("\n"), []
        else:
            buf.append(line.strip())
    if name:
        recs.append((name, len("".join(buf))))
if len(recs) < 10000:
    raise SystemExit(f"only {len(recs)} protein models read")
rows = []
for n, ln in recs:
    m = re.match(r"(\S+) (.*) \[Rousettus aegyptiacus\]$", n)
    if not m:
        raise SystemExit(f"unexpected header {n}")
    acc, prod = m.groups()
    p = prod.replace("PREDICTED: ", "").replace("LOW QUALITY PROTEIN: ", "")
    if re.match(r"coagulation factor XI(-like)?( |$)", p) or p.startswith("plasma kallikrein"):
        rows.append((acc, p, int("LOW QUALITY" in prod), ln))
rows.sort(key=lambda r: (r[1], -r[3], r[0]))
with open(RES / "refseq_models.tsv", "w") as o:
    o.write("accession\tproduct\tlow_quality\tlength_aa\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
print("Raegyp2.0 protein models:", len(recs))
for r in rows:
    print(r)

gp = open(DL / "XP_087669555.gp").read()
length = int(re.search(r"^LOCUS\s+\S+\s+(\d+) aa", gp, re.M).group(1))
lowq = int("LOW QUALITY PROTEIN: coagulation factor XI" in gp)
m = re.search(r"corrected (\d+) genomic stop codon", gp)
if not m:
    raise SystemExit("no corrected-stop note in XP_087669555")
asm = re.search(r"Annotation Name\s+::\s+(\S+)", gp).group(1)
with open(RES / "miniopterus_f11.tsv", "w") as o:
    o.write("accession\tlength_aa\tlow_quality\tcorrected_genomic_stops\tannotation\n")
    o.write(f"XP_087669555.1\t{length}\t{lowq}\t{m.group(1)}\t{asm}\n")
print("XP_087669555:", length, "aa; low quality", lowq, "; corrected stops", m.group(1), asm)
