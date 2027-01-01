"""Download the sequence inputs (called by fetch_data.sh). Files that already exist are kept.

- Genome regions (assemblies.tsv: sequence accession, start, end; 1-based, inclusive) from NCBI E-utilities, one FASTA
  per region in DATA/wild-mammal-knockouts/abcg8_seals/regions/<label>.fna. Each region holds exon 4 of ABCG8. The regions were
  found by aligning the dog ABCG8 locus to each whole assembly with minimap2 and keeping 6 kb on each side of the
  aligned codon 149-175 window (the two chromosome-level Phocini assemblies use a wider 53 kb region); only these
  regions are needed to reproduce the analysis.
- The two query loci: 4,081 bp of dog (NC_049231.1:47,369,369-47,373,449) and walrus (NW_004450373.1:4,288,007-
  4,292,087) genome, each with the codon 149-175 window of ABCG8 exon 4 at positions 2,001-2,081.
- NCBI RefSeq mRNA records (GenBank text) in refseq_models.tsv, and the GenBank records (with features) of the harbor
  and gray seal genome regions, whose ABCG8 CDS features are translated as deposited.
- From the RefSeq records of the four liver genes (ABCG8, ABCG5, ABCB11, CYP7A1 of harbor seal and northern fur seal):
  their CDS (liver/cds.fa) and every 25-mer of those CDS on both strands (liver/cds_kmers25.txt), the pattern list that
  reads_fetch.sbatch uses to keep candidate reads from the liver RNA runs.
"""
import csv
import sys
import time
from io import StringIO
from pathlib import Path

import requests
from Bio import SeqIO

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "abcg8_seals"
UA = {"User-Agent": "generic-research-client/1.0 (python-requests)"}
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
QUERIES = {"dog": ("NC_049231.1", 47369369, 47373449), "walrus": ("NW_004450373.1", 4288007, 4292087)}
GENOMIC_GB = [("NC_143646.1", 64462000, 64515000), ("NC_135721.1", 74224000, 74277000)]
LIVER_GENES = ("ABCG8", "ABCG5", "ABCB11", "CYP7A1")


def get(params):
    for i in range(6):
        r = requests.get(f"{EU}/efetch.fcgi", headers=UA, timeout=300, params=params)
        if r.status_code == 429 or r.status_code >= 500:
            print("WARN", r.status_code, params.get("id"), "retrying", file=sys.stderr)
            time.sleep(10 * (i + 1))
            continue
        r.raise_for_status()
        time.sleep(0.5)
        return r.text
    r.raise_for_status()


def fasta_seq(text):
    return "".join(x.strip() for x in text.splitlines() if not x.startswith(">")).upper()


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(text)
    tmp.rename(path)
    print("wrote", path)


def write_fasta(path, header, seq):
    write_text(path, f">{header}\n" + "".join(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80)))


def have(path):
    return path.exists() and path.stat().st_size > 0


def region(acc, s, e, out):
    if have(out):
        return
    seq = fasta_seq(get({"db": "nuccore", "id": acc, "rettype": "fasta", "retmode": "text",
                         "seq_start": s, "seq_stop": e}))
    if len(seq) != e - s + 1:
        raise RuntimeError(f"{acc}:{s}-{e} returned {len(seq)} bases")
    write_fasta(out, f"{acc}:{s}-{e}", seq)


# genome regions and query loci
for r in csv.DictReader(open(HERE / "assemblies.tsv"), delimiter="\t"):
    region(r["seq_accession"], int(r["start"]), int(r["end"]), D / "regions" / f"{r['label']}.fna")
for name, (acc, s, e) in QUERIES.items():
    region(acc, s, e, D / "queries" / f"{name}.fna")

# RefSeq mRNA records and genomic GenBank records
models = list(csv.DictReader(open(HERE / "refseq_models.tsv"), delimiter="\t"))
for m in models:
    out = D / "refseq" / f"{m['accession']}.gb"
    if not have(out):
        text = get({"db": "nuccore", "id": m["accession"], "rettype": "gb", "retmode": "text"})
        if f"VERSION     {m['accession']}" not in text:
            raise RuntimeError(f"{m['accession']}: record version differs from refseq_models.tsv")
        write_text(out, text)
for acc, s, e in GENOMIC_GB:
    out = D / "refseq" / f"{acc}_{s}_{e}.gb"
    if not have(out):
        write_text(out, get({"db": "nuccore", "id": acc, "rettype": "gbwithparts", "retmode": "text",
                             "seq_start": s, "seq_stop": e}))

# CDS and 25-mer pattern list of the four liver genes
cds_out, km_out = D / "liver" / "cds.fa", D / "liver" / "cds_kmers25.txt"
if not (have(cds_out) and have(km_out)):
    comp = str.maketrans("ACGT", "TGCA")
    lines, kmers = [], set()
    for m in models:
        if "liver read k-mers" not in m["use"]:
            continue
        gene = m["use"].split()[0]
        assert gene in LIVER_GENES, m
        rec = SeqIO.read(StringIO((D / "refseq" / f"{m['accession']}.gb").read_text()), "genbank")
        cds = [f for f in rec.features if f.type == "CDS"]
        if len(cds) != 1:
            raise RuntimeError(f"{m['accession']}: {len(cds)} CDS features")
        s = str(cds[0].extract(rec.seq)).upper()
        lines.append(f">{gene}|{m['accession']}|{m['species'].replace(' ', '_')}\n{s}\n")
        for q in (s, s.translate(comp)[::-1]):
            kmers.update(q[i:i + 25] for i in range(len(q) - 24))
    write_text(cds_out, "".join(lines))
    write_text(km_out, "".join(k + "\n" for k in sorted(kmers)))
print("00_fetch_inputs.py: done")
