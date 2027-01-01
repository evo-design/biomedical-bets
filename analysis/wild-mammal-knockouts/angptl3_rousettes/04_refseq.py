"""NCBI RefSeq protein models of three fruit bat assemblies: which angiopoietin-like (ANGPTL) proteins each annotation
contains, and the best BLASTP hits of human ANGPTL3 among them.

Reads DL/refseq/<accession>_protein.faa.gz for Raegyp2.0 (GCF_001466805.2), mRouAeg1 (GCF_014176215.1), and Pteropus
alecto (GCF_000325575.1), and the BLASTP tables written by 03_compute.sbatch (DATA/wild-mammal-knockouts/angptl3_rousettes/blast/).
Writes
  results/refseq_angptl.tsv   per assembly and ANGPTL member (1 to 8): number of models, longest length, low-quality flag
  results/blast_angptl3.tsv   the three best hits of human ANGPTL3 in each annotation (identity, aligned length, product)
"""
import csv
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "angptl3_rousettes" / "dl" / "refseq"
BL = DATA / "wild-mammal-knockouts" / "angptl3_rousettes" / "blast"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
ASM = [("GCF_001466805.2", "Raegyp2.0", "Rousettus aegyptiacus"), ("GCF_014176215.1", "mRouAeg1", "Rousettus aegyptiacus"),
       ("GCF_000325575.1", "ASM32557v1", "Pteropus alecto")]
# RefSeq product names of the eight ANGPTL proteins
NAMES = {1: "angiopoietin-related protein 1", 2: "angiopoietin-related protein 2", 3: "angiopoietin-related protein 3",
         4: "angiopoietin-related protein 4", 5: "angiopoietin-related protein 5", 6: "angiopoietin-related protein 6",
         7: "angiopoietin-related protein 7", 8: "angiopoietin-like protein 8"}

rows = []
for acc, name, sp in ASM:
    recs, hdr, buf = [], None, []
    with gzip.open(DL / f"{acc}_protein.faa.gz", "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if hdr:
                    recs.append((hdr, len("".join(buf))))
                hdr, buf = line[1:].rstrip("\n"), []
            else:
                buf.append(line.strip())
        recs.append((hdr, len("".join(buf))))
    if len(recs) < 10000:
        raise SystemExit(f"only {len(recs)} models in {acc}")
    for i, nm in NAMES.items():
        hits = []
        for h, ln in recs:
            m = re.match(r"(\S+) (.*) \[(.*)\]$", h)
            prod = m.group(2).replace("PREDICTED: ", "")
            lq = prod.startswith("LOW QUALITY PROTEIN: ")
            prod = prod.replace("LOW QUALITY PROTEIN: ", "")
            if re.match(re.escape(nm) + r"( isoform| |$)", prod) or prod == nm:
                hits.append((ln, int(lq)))
        rows.append(dict(accession=acc, assembly=name, species=sp, member=f"ANGPTL{i}", n_models=len(hits),
                         longest_aa=max((h[0] for h in hits), default=0),
                         all_low_quality=int(bool(hits) and all(h[1] for h in hits))))
with open(RES / "refseq_angptl.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)

out = []
for acc, name, sp in ASM:
    hits = [l.rstrip("\n").split("\t") for l in open(BL / f"{acc}.angptl3.tsv")]
    if not hits:
        raise SystemExit(f"no BLASTP hits for ANGPTL3 in {acc}")
    seen = []
    for h in hits:  # outfmt: qseqid sseqid pident length qstart qend qlen sstart send slen evalue bitscore stitle
        if h[1] in [s[1] for s in seen]:
            continue
        seen.append(h)
        if len(seen) == 3:
            break
    for rank, h in enumerate(seen, 1):
        out.append(dict(accession=acc, assembly=name, rank=rank, subject=h[1], pident=float(h[2]), aln_len=int(h[3]),
                        qcov=round((int(h[5]) - int(h[4]) + 1) / int(h[6]), 3), evalue=h[10], bitscore=float(h[11]),
                        product=re.sub(r"^\S+ ", "", h[12])))
with open(RES / "blast_angptl3.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
for r in out:
    print(r)
