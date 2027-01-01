"""How the NCBI RefSeq gene models of seal ABCG8 keep a full-length reading frame.

1. For each ABCG8 mRNA model in refseq_models.tsv, read the GenBank record and record whether the product is labeled
   "LOW QUALITY PROTEIN" and how many bases the model inserts into or deletes from the genome sequence to represent the
   inferred CDS (the record's "modified relative to its source genomic sequence" note).
2. For the harbor and gray seal chromosome-level assemblies, read the annotated genome region (GenBank with features),
   take the ABCG8 CDS feature as deposited (its genomic segments joined without the inserted bases), translate it, and
   count internal stop codons.

Writes results/refseq_models.tsv and results/refseq_genomic_cds.tsv.
"""
import csv
import re
import sys
from io import StringIO
from pathlib import Path

from Bio import SeqIO

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "abcg8_seals" / "refseq"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
GENOMIC = [("NC_143646.1_64462000_64515000", "Phoca vitulina", "Harbor seal"),
           ("NC_135721.1_74224000_74277000", "Halichoerus grypus", "Gray seal")]


def count(pattern, text):
    m = re.search(pattern, text)
    return int(m.group(1)) if m else 0


rows = []
for m in csv.DictReader(open(HERE / "refseq_models.tsv"), delimiter="\t"):
    if m["use"].split(";")[0] != "ABCG8 model":
        continue
    text = (D / f"{m['accession']}.gb").read_text()
    flat = " ".join(text.split())
    note = re.search(r"modified relative to its source genomic sequence to represent the inferred CDS: ([^;\"]+(?:; "
                     r"(?:inserted|deleted|substituted)[^;\"]+)*)", flat)
    note = note.group(1) if note else ""
    ins = count(r"inserted (\d+) bases?", note)
    dele = count(r"deleted (\d+) bases?", note)
    rows.append(dict(accession=m["accession"], species=m["species"], common_name=m["common_name"], group=m["group"],
                     low_quality=int("LOW QUALITY PROTEIN" in flat), inserted_bases=ins, deleted_bases=dele,
                     net_inserted=ins - dele, note=note or "-"))
with open(RES / "refseq_models.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

out = []
for stem, species, common in GENOMIC:
    rec = SeqIO.read(StringIO((D / f"{stem}.gb").read_text()), "genbank")
    cds = [f for f in rec.features if f.type == "CDS" and f.qualifiers.get("gene") == ["ABCG8"]]
    if len(cds) != 1:
        raise RuntimeError(f"{stem}: {len(cds)} ABCG8 CDS features")
    f = cds[0]
    nt = f.extract(rec.seq)
    aa = str(nt[:len(nt) - len(nt) % 3].translate())
    out.append(dict(region=stem, species=species, common_name=common, protein_id=f.qualifiers["protein_id"][0],
                    segments=len(f.location.parts), cds_nt=len(nt), nt_mod3=len(nt) % 3,
                    internal_stops=aa[:-1].count("*"), exception="; ".join(f.qualifiers.get("exception", [])) or "-"))
with open(RES / "refseq_genomic_cds.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
for r in rows + out:
    print(r)
