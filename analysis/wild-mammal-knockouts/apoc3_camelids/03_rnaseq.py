"""Count liver RNA reads that carry the camelid APOC3 stop allele, the ancestral codon, and the exon 3 to exon 4 splice.

Reads the first 4,000,000 spots (both mates) of each run in rnaseq_runs.tsv from
DATA/wild-mammal-knockouts/apoc3_camelids/rnaseq/<run>_first4000000.fastq.gz and counts reads that contain each diagnostic 19-mer on
either strand. The k-mers are taken from the Bactrian camel assembly (Camelus.1.0 region); the script checks that
each one, or each half of a splice junction, occurs in that region.

  stop_TAA            9 nt before the camelid codon at the human E83 position, the TAA codon, 7 nt after
  anc_GAG, anc_GAA    the same 19 nt with the ancestral glutamate codons in place of TAA (absent from the genome)
  spliced_ex3_ex4     last 9 nt of the camelid exon 3 (...GCAGGCTAG) joined to the first 10 nt of exon 4 (GGACTGGGTG)
  unspliced_ex3       the same exon 3 end followed by the first 10 nt of the next intron (GTATGTCATC)
  exon4_after_stop    19 nt of exon 4 downstream of the stop, inside the 17 codons that the stop removes

Writes results/rnaseq_kmers.tsv (run, k-mer, sequence, reads).
"""
import csv
import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "apoc3_camelids"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

K = {"stop_TAA": "AAGTTCTCTTAATTCTGGG", "anc_GAG": "AAGTTCTCTGAGTTCTGGG", "anc_GAA": "AAGTTCTCTGAATTCTGGG",
     "spliced_ex3_ex4": "GCAGGCTAG" + "GGACTGGGTG", "unspliced_ex3": "GCAGGCTAG" + "GTATGTCATC",
     "exon4_after_stop": "GAGCCTATCCCCAAGGCCA"}


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


region = "".join(x.strip() for x in open(D / "regions" / "cambac_camelus1.fna") if not x.startswith(">")).upper()
both = region + "|" + rc(region)
for k in ("stop_TAA", "unspliced_ex3", "exon4_after_stop"):
    if K[k] not in both:
        raise SystemExit(f"k-mer {k} not found in the Bactrian camel region")
for k in ("anc_GAG", "anc_GAA", "spliced_ex3_ex4"):
    if K[k] in both:
        raise SystemExit(f"k-mer {k} unexpectedly found in the genome region")
if "GTGAAGCAGGCTAG" not in both or "CCAGGGACTGGGTG" not in both:
    raise SystemExit("splice-junction halves not found in the Bactrian camel region")

pats = {k: (v, rc(v)) for k, v in K.items()}
rows = []
for run in csv.DictReader(open(HERE / "rnaseq_runs.tsv"), delimiter="\t"):
    fq = D / "rnaseq" / f"{run['run']}_first{run['spots_read']}.fastq.gz"
    counts = dict.fromkeys(K, 0)
    n = 0
    with gzip.open(fq, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 != 1:
                continue
            n += 1
            s = line.rstrip()
            for k, (a, b) in pats.items():
                if a in s or b in s:
                    counts[k] += 1
    if n < 2 * int(run["spots_read"]) * 0.9:
        raise SystemExit(f"{fq}: only {n} reads")
    rows.append({"run": run["run"], "kmer": "reads_scanned", "sequence": "", "reads": n})
    for k in K:
        rows.append({"run": run["run"], "kmer": k, "sequence": K[k], "reads": counts[k]})
    print(run["run"], n, counts, flush=True)

with open(RES / "rnaseq_kmers.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=["run", "kmer", "sequence", "reads"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
